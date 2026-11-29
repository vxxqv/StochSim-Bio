import { expectedCount, readData, stateAt, toCSV } from "./trajectory.mjs";

const el = (id) => document.getElementById(id);
const timeInput = el("time");
const canvas = el("chart");
const chart = canvas.getContext("2d");
const forcedColors = matchMedia("(forced-colors: active)");
const reduceMotion = matchMedia("(prefers-reduced-motion: reduce)");
const timer = new Intl.NumberFormat("en", { minimumFractionDigits: 2, maximumFractionDigits: 2 });
const average = new Intl.NumberFormat("en", { maximumFractionDigits: 2 });
let data;
let trace;
let time = 0;
let frame = null;

function fillOptions(select, values) {
  const previous = select.value;
  select.replaceChildren(...values.map((value) => new Option(value, value)));
  if (values.some((value) => String(value) === previous)) select.value = previous;
}

function updateReadout() {
  const { index, count } = stateAt(trace.events, time);
  el("state-a").textContent = trace.population - count;
  el("state-b").textContent = count;
  el("time-label").textContent = timer.format(time);
  timeInput.setAttribute("aria-valuetext", `${timer.format(time)} model time. A ${trace.population - count}, B ${count}.`);
  el("event-position").textContent = index === 0 ? "Initial state" : `${index} of ${trace.events.length - 1} reactions so far`;
  if (reduceMotion.matches) el("play").textContent = time === data.duration ? "Jump to start" : "Jump to end";
  draw();
}

function draw() {
  if (!chart || !trace) return;
  const bounds = canvas.getBoundingClientRect();
  const width = bounds.width;
  const height = bounds.height;
  if (width === 0 || height === 0) return;
  const density = Math.min(window.devicePixelRatio, 3);
  if (canvas.width !== Math.round(width * density) || canvas.height !== Math.round(height * density)) {
    canvas.width = Math.round(width * density);
    canvas.height = Math.round(height * density);
  }
  const style = getComputedStyle(canvas);
  const color = (token) => forcedColors.matches ? style.color : style.getPropertyValue(token).trim();
  const left = width < 375 ? 36 : 48;
  const right = width - 13;
  const top = 25;
  const bottom = height - 37;
  const x = (t) => left + (right - left) * t / data.duration;
  const y = (count) => bottom - (bottom - top) * count / trace.population;

  chart.setTransform(density, 0, 0, density, 0, 0);
  chart.clearRect(0, 0, width, height);
  chart.font = "12px system-ui, sans-serif";
  chart.fillStyle = color("--muted");
  chart.strokeStyle = color("--line");
  chart.lineWidth = 1;
  chart.textBaseline = "middle";
  chart.textAlign = "right";
  for (let tick = 0; tick <= 4; tick += 1) {
    const count = Math.round(trace.population * tick / 4);
    const row = y(count);
    chart.fillText(count, left - 9, row);
    chart.globalAlpha = forcedColors.matches ? 0.26 : 1;
    chart.beginPath();
    chart.moveTo(left, row);
    chart.lineTo(right, row);
    chart.stroke();
    chart.globalAlpha = 1;
  }
  chart.textAlign = "center";
  for (let tick = 0; tick <= 4; tick += 1) {
    const value = tick * data.duration / 4;
    chart.fillText(value.toString(), x(value), bottom + 13);
  }
  chart.fillText("Model time", (left + right) / 2, height - 5);
  chart.textAlign = "left";
  chart.fillText("B count", 4, 9);

  chart.save();
  chart.beginPath();
  chart.rect(left, top, right - left, bottom - top);
  chart.clip();
  if (!forcedColors.matches && time < data.duration) {
    chart.fillStyle = "#1019205e";
    chart.fillRect(x(time), top, right - x(time), bottom - top);
  }
  chart.beginPath();
  chart.strokeStyle = color("--trace");
  chart.lineWidth = 2;
  chart.moveTo(left, y(0));
  let previous = 0;
  for (const [point, count] of trace.events) {
    chart.lineTo(x(point), y(previous));
    chart.lineTo(x(point), y(count));
    previous = count;
  }
  chart.lineTo(right, y(previous));
  chart.stroke();

  if (el("mean-toggle").checked) {
    chart.setLineDash([7, 5]);
    chart.strokeStyle = color("--expectation");
    chart.lineWidth = 1.65;
    chart.beginPath();
    chart.moveTo(left, bottom);
    for (let point = 1; point <= 128; point += 1) {
      const t = point * data.duration / 128;
      const count = expectedCount(trace.population, t, data.rates.forward, data.rates.reverse);
      chart.lineTo(x(t), y(count));
    }
    chart.stroke();
    chart.setLineDash([]);
  }
  chart.strokeStyle = color("--text");
  chart.lineWidth = 1;
  chart.beginPath();
  chart.moveTo(x(time), top);
  chart.lineTo(x(time), bottom);
  chart.stroke();
  chart.restore();
  chart.fillStyle = color("--trace");
  chart.beginPath();
  chart.arc(x(time), y(stateAt(trace.events, time).count), 4, 0, Math.PI * 2);
  chart.fill();
}

function setTime(next) {
  time = next;
  timeInput.value = next;
  updateReadout();
}

function stop() {
  if (frame === null) return;
  cancelAnimationFrame(frame);
  frame = null;
  el("play").textContent = "Play trace";
}

function selectionChanged() {
  stop();
  const population = Number(el("population").value);
  const seed = Number(el("seed").value);
  trace = data.trajectories.find((candidate) => candidate.population === population && candidate.seed === seed);
  el("events").textContent = trace.events.length - 1;
  el("mean").textContent = average.format(trace.timeWeightedMeanB);
  setTime(data.duration);
}

function populationChanged() {
  const population = Number(el("population").value);
  const seeds = data.trajectories.filter((item) => item.population === population).map((item) => item.seed);
  fillOptions(el("seed"), seeds);
  selectionChanged();
}

function playback() {
  if (frame !== null) {
    stop();
    return;
  }
  if (reduceMotion.matches) {
    setTime(time === data.duration ? 0 : data.duration);
    return;
  }
  const initial = time === data.duration ? 0 : time;
  const started = performance.now();
  setTime(initial);
  el("play").textContent = "Pause trace";
  function advance(now) {
    const next = Math.min(data.duration, initial + data.duration * (now - started) / 5500);
    setTime(next);
    if (next === data.duration) stop();
    else frame = requestAnimationFrame(advance);
  }
  frame = requestAnimationFrame(advance);
}

function download() {
  const file = new Blob([toCSV(trace)], { type: "text/csv;charset=utf-8" });
  const url = URL.createObjectURL(file);
  const link = document.createElement("a");
  link.href = url;
  link.download = `stochsim-${trace.population}-seed-${trace.seed}.csv`;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

async function initialize() {
  const response = await fetch("./examples/trajectories.json", { credentials: "omit" });
  if (!response.ok) throw new Error("Trajectory data unavailable");
  data = readData(await response.json());
  fillOptions(el("population"), [...new Set(data.trajectories.map((item) => item.population))]);
  timeInput.max = data.duration;
  el("workspace").hidden = false;
  el("engine-note").textContent = `The Python Gillespie engine generated these six paths with NumPy ${data.numpyVersion}.`;
  populationChanged();
  el("population").addEventListener("change", populationChanged);
  el("seed").addEventListener("change", selectionChanged);
  el("mean-toggle").addEventListener("change", () => {
    el("mean-legend").hidden = !el("mean-toggle").checked;
    draw();
  });
  timeInput.addEventListener("input", () => {
    stop();
    setTime(Number(timeInput.value));
  });
  const syncMotion = () => {
    stop();
    el("play").textContent = "Play trace";
    updateReadout();
  };
  syncMotion();
  reduceMotion.addEventListener("change", syncMotion);
  forcedColors.addEventListener("change", draw);
  el("play").addEventListener("click", playback);
  el("download").addEventListener("click", download);
  new ResizeObserver(draw).observe(el("chart-wrap"));
}

initialize().catch(() => {
  el("workspace").hidden = true;
  el("message").hidden = false;
  el("message").textContent = "The saved trajectories could not be opened. Download the data below and try again.";
});
