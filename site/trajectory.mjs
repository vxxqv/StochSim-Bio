export function stateAt(events, time) {
  let start = 0;
  let end = events.length;
  while (start + 1 < end) {
    const mid = Math.floor((start + end) / 2);
    if (events[mid][0] <= time) start = mid;
    else end = mid;
  }
  return { index: start, count: events[start][1] };
}

export function expectedCount(total, time, forward, reverse) {
  const rate = forward + reverse;
  return total * (forward / rate) * -Math.expm1(-rate * time);
}

export function readData(value) {
  if (value?.schemaVersion !== 1 || !Number.isFinite(value.duration) || value.duration <= 0 ||
      !Number.isFinite(value.rates?.forward) || value.rates.forward <= 0 ||
      !Number.isFinite(value.rates?.reverse) || value.rates.reverse <= 0 ||
      typeof value.numpyVersion !== "string" || !Array.isArray(value.trajectories) ||
      value.trajectories.length === 0 || value.trajectories.length > 24) {
    throw new Error("Unsupported trajectory data");
  }
  const keys = new Set();
  for (const trace of value.trajectories) {
    if (!Number.isSafeInteger(trace.population) || trace.population < 1 || trace.population > 10_000 ||
        !Number.isSafeInteger(trace.seed) || trace.seed < 0 ||
        !Number.isFinite(trace.timeWeightedMeanB) || trace.timeWeightedMeanB < 0 ||
        trace.timeWeightedMeanB > trace.population || !Array.isArray(trace.events) ||
        trace.events.length === 0 || trace.events.length > 10_000) {
      throw new Error("Invalid trajectory");
    }
    const key = `${trace.population}/${trace.seed}`;
    if (keys.has(key)) throw new Error("Duplicate trajectory");
    keys.add(key);
    let previousTime = -1;
    let previousCount = -1;
    for (const event of trace.events) {
      if (!Array.isArray(event) || event.length !== 2) throw new Error("Invalid trajectory event");
      const [time, count] = event;
      if (!Number.isFinite(time) || time < 0 || time <= previousTime || time > value.duration ||
          !Number.isSafeInteger(count) || count < 0 || count > trace.population ||
          Math.abs(count - previousCount) !== 1 || (previousTime < 0 && time !== 0)) {
        throw new Error("Invalid trajectory event");
      }
      previousTime = time;
      previousCount = count;
    }
  }
  return value;
}

export function toCSV(trace) {
  return ["time,state_a,state_b", ...trace.events.map(([time, count]) =>
    `${time},${trace.population - count},${count}`)].join("\n") + "\n";
}
