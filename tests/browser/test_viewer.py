"""Exercise the served trajectory replay in Chromium against the saved traces."""

import csv
from decimal import Decimal
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
from threading import Thread
import unittest
from urllib.parse import urlsplit

from playwright.sync_api import expect, sync_playwright


SITE = Path(__file__).resolve().parents[2] / "site"
FIXTURE = SITE / "examples" / "trajectories.json"


class QuietHandler(SimpleHTTPRequestHandler):
    def log_message(self, format, *args):
        pass


class ReplayTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(FIXTURE.read_bytes(), parse_float=Decimal)
        server = ThreadingHTTPServer(("127.0.0.1", 0), partial(QuietHandler, directory=SITE))
        cls.addClassCleanup(server.server_close)
        cls.origin = f"http://127.0.0.1:{server.server_port}"
        worker = Thread(target=server.serve_forever, daemon=True)
        worker.start()
        cls.addClassCleanup(worker.join, 5)
        cls.addClassCleanup(server.shutdown)

        playwright = sync_playwright().start()
        cls.addClassCleanup(playwright.stop)
        cls.browser = playwright.chromium.launch()
        cls.addClassCleanup(cls.browser.close)

    def open_replay(self, width, **options):
        context = self.browser.new_context(viewport={"width": width, "height": 800}, **options)
        self.addCleanup(context.close)
        external = []
        errors = []

        def allow_local_only(route):
            url = urlsplit(route.request.url)
            if f"{url.scheme}://{url.netloc}" == self.origin:
                route.continue_()
            else:
                external.append(route.request.url)
                route.abort()

        context.route("**/*", allow_local_only)
        page = context.new_page()
        page.on("pageerror", lambda error: errors.append(str(error)))
        self.addCleanup(self.assertEqual, errors, [])
        self.addCleanup(self.assertEqual, external, [])
        self.assertTrue(page.goto(self.origin + "/").ok)
        expect(page.get_by_role("heading", name="Trajectory replay")).to_be_visible()
        self.assertTrue(page.evaluate("document.documentElement.scrollWidth <= innerWidth"))
        plot = page.get_by_role("img", name="Step plot", exact=False)
        expect(plot).to_be_visible()
        self.assertTrue(plot.evaluate("""canvas => {
            const context = canvas.getContext('2d');
            const pixels = context.getImageData(0, 0, canvas.width, canvas.height).data;
            return pixels.some((channel, i) => i % 4 === 3 && channel > 0);
        }"""))
        return page, plot

    def assert_state(self, page, time, trace):
        index, count = next(
            (index, count) for index, (event_time, count) in reversed(list(enumerate(trace["events"])))
            if event_time <= time
        )
        state_a = trace["population"] - count
        expect(page.locator("#state-a")).to_have_text(str(state_a))
        expect(page.locator("#state-b")).to_have_text(str(count))
        expect(page.get_by_role("slider", name="Time")).to_have_attribute(
            "aria-valuetext", f"{time:.2f} model time. A {state_a}, B {count}."
        )
        position = f"{index} of {len(trace['events']) - 1} reactions so far" if index else "Initial state"
        expect(page.get_by_text(position, exact=True)).to_be_visible()

    def test_desktop_selection_and_downloads_match_saved_traces(self):
        page, plot = self.open_replay(1280)
        population = page.get_by_role("combobox", name="Total molecules")
        seed = page.get_by_role("combobox", name="Random seed")
        slider = page.get_by_role("slider", name="Time")
        duration = self.data["duration"]
        original_plot = plot.evaluate("canvas => canvas.toDataURL()")

        for trace in self.data["trajectories"]:
            with self.subTest(population=trace["population"], seed=trace["seed"]):
                population.select_option(str(trace["population"]))
                seed.select_option(str(trace["seed"]))
                expect(page.locator("#events")).to_have_text(str(len(trace["events"]) - 1))
                expect(slider).to_have_value(str(duration))
                self.assert_state(page, duration, trace)
        self.assertNotEqual(plot.evaluate("canvas => canvas.toDataURL()"), original_plot)

        # Scrubbing chooses the readout only. The downloaded CSV contains the entire selected trace.
        slider.press("Home")
        selected = self.data["trajectories"][-1]
        with page.expect_download() as csv_download:
            page.get_by_role("button", name="Download selected CSV").click()
        download = csv_download.value
        self.assertEqual(download.suggested_filename, f"stochsim-{selected['population']}-seed-{selected['seed']}.csv")
        with download.path().open(encoding="utf-8", newline="") as source:
            rows = csv.reader(source)
            self.assertEqual(next(rows), ["time", "state_a", "state_b"])
            self.assertEqual(
                [(Decimal(time), int(a), int(b)) for time, a, b in rows],
                [(Decimal(time), selected["population"] - count, count) for time, count in selected["events"]],
            )

        with page.expect_download() as json_download:
            page.get_by_role("link", name="Download all six traces").click()
        self.assertEqual(json_download.value.path().read_bytes(), FIXTURE.read_bytes())

    def test_mobile_keyboard_forced_colors_and_reduced_motion(self):
        page, plot = self.open_replay(320, forced_colors="active", reduced_motion="reduce")
        trace = self.data["trajectories"][0]
        duration = self.data["duration"]
        population = page.get_by_role("combobox", name="Total molecules")
        seed = page.get_by_role("combobox", name="Random seed")
        toggle = page.get_by_role("checkbox", name="Show expected count")
        slider = page.get_by_role("slider", name="Time")

        page.keyboard.press("Tab")
        expect(page.get_by_role("link", name="Skip to replay")).to_be_focused()
        page.keyboard.press("Enter")
        expect(page.get_by_role("region", name="Trajectory replay")).to_be_focused()
        for control in (population, seed, toggle):
            page.keyboard.press("Tab")
            expect(control).to_be_focused()
        expect(toggle).to_have_css("outline-style", "solid")
        with_expected = plot.evaluate("canvas => canvas.toDataURL()")
        page.keyboard.press("Space")
        expect(toggle).not_to_be_checked()
        expect(page.get_by_text("Expected B count", exact=True)).to_be_hidden()
        self.assertNotEqual(plot.evaluate("canvas => canvas.toDataURL()"), with_expected)

        page.keyboard.press("Tab")
        expect(page.get_by_role("button", name="Jump to start")).to_be_focused()
        page.keyboard.press("Enter")
        expect(slider).to_have_value("0")
        self.assert_state(page, 0, trace)
        expect(page.get_by_role("button", name="Jump to end")).to_be_focused()
        page.keyboard.press("Space")
        self.assert_state(page, duration, trace)

        page.keyboard.press("Tab")
        expect(slider).to_be_focused()
        page.keyboard.press("Home")
        expect(slider).to_have_value("0")
        self.assert_state(page, 0, trace)
        page.keyboard.press("End")
        expect(slider).to_have_value(str(duration))
        self.assert_state(page, duration, trace)
        self.assertTrue(page.evaluate("document.documentElement.scrollWidth <= innerWidth"))

    def test_default_playback_advances_then_keeps_the_paused_selection(self):
        page, _ = self.open_replay(1280)
        page.clock.install()
        slider = page.get_by_role("slider", name="Time")
        page.get_by_role("button", name="Play trace").press("Enter")
        pause = page.get_by_role("button", name="Pause trace")
        expect(pause).to_be_focused()
        page.clock.run_for(500)
        self.assertGreater(Decimal(slider.input_value()), 0)
        self.assertLess(Decimal(slider.input_value()), self.data["duration"])

        pause.press("Space")
        expect(page.get_by_role("button", name="Play trace")).to_be_focused()
        paused_at = slider.input_value()
        page.clock.run_for(500)
        expect(slider).to_have_value(paused_at)
        self.assert_state(page, Decimal(paused_at), self.data["trajectories"][0])


if __name__ == "__main__":
    unittest.main()
