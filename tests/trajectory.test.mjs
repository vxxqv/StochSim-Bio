import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import test from "node:test";

import { expectedCount, readData, stateAt, toCSV } from "../site/trajectory.mjs";

const raw = await readFile(new URL("../site/examples/trajectories.json", import.meta.url), "utf8");

test("read states exactly at events and during their holding intervals", () => {
  const events = [[0, 0], [0.5, 1], [1.6, 0], [2, 1]];
  for (const [time, index, count] of [[0, 0, 0], [0.49, 0, 0], [0.5, 1, 1], [1.4, 1, 1], [2, 3, 1], [16, 3, 1]]) {
    assert.deepEqual(stateAt(events, time), { index, count });
  }
});

test("expected occupancy has the analytical initial and equilibrium limits", () => {
  assert.equal(expectedCount(24, 0, 0.55, 0.35), 0);
  assert.ok(Math.abs(expectedCount(24, 40, 0.55, 0.35) - (24 * 0.55 / 0.90)) < 1e-12);
  assert.ok(Math.abs(expectedCount(96, 1, 0.55, 0.35) - 4 * expectedCount(24, 1, 0.55, 0.35)) < 1e-12);
});

test("the browser fixture and exact event CSV agree", () => {
  const data = readData(JSON.parse(raw));
  assert.equal(data.trajectories.length, 6);
  const selected = data.trajectories[0];
  const [header, ...rows] = toCSV(selected).trimEnd().split("\n");
  assert.equal(header, "time,state_a,state_b");
  assert.equal(rows.length, selected.events.length);
  rows.forEach((row, index) => {
    const [time, left, right] = row.split(",").map(Number);
    assert.deepEqual([time, right], selected.events[index]);
    assert.equal(left + right, selected.population);
  });
});

test("malformed event data cannot render a trajectory", () => {
  const data = JSON.parse(raw);
  data.trajectories[0].events[1] = [0, 1];
  assert.throws(() => readData(data), /Invalid trajectory event/);
});
