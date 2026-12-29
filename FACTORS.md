# Gate, window or onset rule?

Rule A and rule B in this project differ in two ways at once. A has a −40 mV height gate and measures prominence over the whole record. B has no gate and measures prominence inside ±5 ms. Here the two are crossed, so each can be judged alone.

## Design, fixed before the evaluation run

- Candidate rules: gate on or off, times a whole-record or ±5 ms window. Prominence stays 12 mV.
- Onset rules, unchanged: −15 mV (voltage) and 30 mV/ms (slope), at most 3 ms back, 1.5 ms refractory time.
- Second contrast: the candidate sample numbers of the unaltered trace are held fixed and only the onset step sees the altered trace.
- Simulated: seeds 48000–48199, never used before, 200 traces at each height of the ninth planted event, 10 to 60 mV above rest in 5 mV steps. The same seed gives the same noise, timing and shapes at every height and for every rule.
- Changes to the trace: ±15 mV offset, gain 0.9 and 1.1 about 0 mV, three 0.15 ms rectangles of 20 or 40 mV at 31, 45 and 84 ms, and both with +15 mV.
- Events are matched within 0.5 ms. Against the unaltered trace each is retained, moved to another sample, replaced (one lost and one gained within 1.5 ms), lost or added. A detection that matches an inserted rectangle is an artifact false positive.
- A decision is an exact tie when a compared value is within 1e-9 of its limit. Identity is required only away from ties. None of the evaluation comparisons was a tie.
- Smoothing is offline: a symmetric 0.06 ms Gaussian and centred differences use samples after the point they decide about.
- Uncertainty: 95% bootstrap over traces. Where no trace changes, the one-sided 95% upper bound on the share of traces that could change is 1.49%.

## Slope spikes added per trace by +15 mV

| Height of ninth event (mV above rest) | Gate on, whole record | Gate on, ±5 ms | Gate off, whole record | Gate off, ±5 ms |
|---:|---:|---:|---:|---:|
| 10 | 0.01 | 0.01 | 0.00 | 0.00 |
| 15 | 0.93 | 0.93 | 0.00 | 0.00 |
| 20 | 1.00 | 1.00 | 0.00 | 0.00 |
| 25 | 0.61 | 0.61 | 0.00 | 0.00 |
| 30 | 0.10 | 0.10 | 0.00 | 0.00 |
| 35 | 0.00 | 0.00 | 0.00 | 0.00 |
| 40 | 0.00 | 0.00 | 0.00 | 0.00 |
| 45 | 0.00 | 0.00 | 0.00 | 0.00 |
| 50 | 0.00 | 0.00 | 0.00 | 0.00 |
| 55 | 0.00 | 0.00 | 0.00 | 0.00 |
| 60 | 0.00 | 0.00 | 0.00 | 0.00 |

The window changed no candidate in any of the 2,200 unaltered simulated traces. The heights were chosen around the gate, so this says nothing about how often such peaks occur. Because the windows agreed on every unaltered trace, the simulation cannot show that the window is harmless in general.

With fixed candidates no offset from −30 to +30 mV changed a slope decision, and moving trace, voltage threshold and gate together recovered every voltage call. The voltage rule alone does change: it gains or loses events under ±15 mV with any candidate rule.

An offset of −15 mV is the other direction: with the gate the slope rule loses 1,493 of 14,766 detections over all heights, without it none.

A gain error is not an offset. It scales slopes and, about 0 mV, also shifts the level. It changes slope counts under all four rules. Under gain the windows did differ, by one slope event in one of 200 traces, at 15 mV without the gate, for gain 0.9 and for 1.1.

## What the gate buys

| Inserted rectangles, 600 at each of 11 event heights | Gate on, slope rule | Gate off, slope rule |
|---|---:|---:|
| 20 mV | 0 accepted | 6,600 accepted |
| 40 mV | 6,600 accepted | 6,600 accepted |

The rectangles are the same 600 at every event height, three in each of 200 traces. Only the ninth event differs, so 6,600 is not a count of independent cases.

This protection depends on the level. On the depolarized steps of the recorded sweeps without spikes, the gate lets the 20 mV rectangles through.

## The recorded cell

One cell of one mouse, sweeps already analyzed before, no human labels. All four candidate rules accept the same 105 slope events in sweeps 20–22 and 24 in sweeps 18 and 32–34, at −15, 0 and +15 mV offset and gain 0.9 and 1.1. The window does change the candidate list here: sweeps 20–22 give 107 candidates with the whole-record window and 105 with the ±5 ms window. None of the extra ones is accepted.

The sweeps without spikes have 500 ms steps, so only the rectangle at 200 ms falls inside the analysis window: one per sweep, 5 scored of 15 inserted. The slope rule accepts all 5 at either height under all four rules. The voltage rule accepts 0 of the 20 mV and 3 of the 40 mV ones. These are recordings with added artificial transients, not recorded artifacts.

## Run it

```sh
python factors.py --jobs 3               # simulated part, about 2 min on 3 processes
python factors.py local/mouse.nwb --jobs 3   # also the recorded sweeps
python factors_check.py local/mouse.nwb  # analytic, second detector, clock and scale
```

Outputs are in [factors/](factors/): `summary.json` (counts, contrasts, intervals, outcomes per planted event, identity checks), `changes.csv.gz` (every moved, replaced, lost or added event with its peak sample, time and onset), `weak.csv.gz` (the ninth event in every trace, with height above baseline and absolute mV), `measured.json`, `measured_events.csv` and `checks.json`. An event ID is the sweep or seed plus the sample number of the peak.

Without the recording, both programs leave the stored recorded results as they are.
