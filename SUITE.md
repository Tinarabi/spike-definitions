# Artifact suite protocol

Written before the suite settings were opened. The settings (conditions, inserted waveforms, offsets, gains, seeds, match tolerance, extra gate and window values) were chosen separately from the analysis code, which was frozen first. All traces are simulated. The recorded signal type is intracellular voltage, and nothing here is a statement about extracellular recordings.

No second recorded cell is available. The suite is the stated alternative, and the second cell stays open.

## Question

Which step changes the accepted events: the −40 mV candidate gate, the prominence window, or the onset rule?

## Fixed

The spike rules of `origins.py` and `factors.py`: Gaussian smoothing 0.06 ms, onset at −15 mV (voltage) or 30 mV/ms (slope), 3 ms search, 1.5 ms refractory time, prominence 12 mV. The four candidate rules are gate on or off, times a whole-record or ±5 ms window. Extra gate values and half windows in the settings are reported as sensitivity, never used to pick a rule.

Each trace is `origins.planted(seed, weak)` plus the inserted waveforms, then gain and offset, then smoothing. The same seed is used in every condition, so conditions are paired.

## Event table

For each condition, variant, candidate rule and onset rule: accepted, found planted events, artifact false positives (accepted, matching no planted event, inside the span where an inserted waveform reaches 10% of its peak), other false positives, and events retained, moved, replaced, lost and added. The changes are counted three times: against the same seed without inserted waveforms (`clean`), against the same condition with offset 0 and gain 1 (`self`), and as `self` with the candidates held fixed so that only the onset step sees the change. Every planted event gets exactly one outcome per rule.

## Controls, seeds 61000–61099, chosen here

A suite without a case that must fail and a case that must pass cannot show anything. If one of these does not behave as written, the suite result is reported as not interpretable. Offsets 0 and ±15 mV are run for all of them; the statements below are for offset 0.

| Control | Must happen |
|---|---|
| noise only, no events | no accepted event under any rule, variant, gate or window |
| planted trace, nothing inserted | no false positive |
| three 20 mV, 0.15 ms rectangles | slope rule: the gate rejects all of them, without the gate at least 99% are accepted |
| three 40 mV rectangles | slope rule: every rule accepts at least 99% |
| one plateau event: 30 mV rise in 0.3 ms held for 8 ms, with an 8 mV overshoot | slope rule: the whole-record window accepts it in at least 95% of traces, the ±5 ms window in at most 5% |

The plateau is built so that the two windows must disagree. It shows that the window can matter. It does not show that it matters for any event of interest.

## Predictions and what would falsify them

- **P1.** With candidates held fixed, a constant offset changes no slope decision, and no slope onset by more than 1e-6 ms, away from exact ties (within 1e-9 of a limit). Offsets tested: every one in the settings with gain 1, and always ±15 mV.
- **P2.** Shifting the voltage threshold and the gate with the voltage recovers the voltage decisions, to the same tolerance.
- **P3.** Without the gate, with candidates chosen afresh, an offset variant of the settings with gain 1 changes no slope event (none replaced, lost or added against `self`).

P1 to P3 follow from the arithmetic of the rules. A failure would mean an error in the code or in the reasoning. The size of the gate, window, gain and artifact effects is not predicted.

## The window

The earlier simulation could not test the window, because both windows chose the same candidates in every unaltered trace. Here the window counts as tested by the suite only if at least one trace of a condition in the settings has different candidates under the whole-record window and some ±window at the same gate. Accepted events that differ are counted separately. If no trace differs, the window stays untested by the suite, whatever the plateau control shows.

## Uncertainty and limits

Intervals are 95% bootstrap intervals over traces. Traces are not animals or cells, and conditions sharing a seed are not independent cases. The fraction of events affected depends on where the waveforms were put and says nothing about how often such events occur. Smoothing is offline and looks ahead.

## Changes after freezing

A repair needed to read the settings is listed below with its date and what had been seen.

- **25 December 2026, loader.** The settings give each waveform as a sentence in words, with two that draw from seeded generators, where the frozen loader expected an expression. `suite.py` now has one transcription per waveform, tied to the exact sentence. Seen at that point: the settings file only, and no result on any of its conditions. No rule, limit, control, prediction or setting changed.
- **25 December 2026, record.** The git history does not show the freeze; the frozen copies and their hashes are kept outside the repository.
- **25 December 2026, artifact spans.** "Inside the span" above is applied by the frozen code with a margin of the match tolerance, 0.5 ms, on each side. The protocol did not say so. Without the margin no extra event changes class.
- The settings ask for the extra gate values and half windows one at a time. The frozen grid crosses all of them, which contains those cases.
