# Which step changed the spike count?

A study on simulated intracellular voltage traces, with a short note on one recorded mouse cell.

**Not established, and where it fails.** The prominence window is untested by the suite. No second recorded cell was available, and the one recorded cell has no human labels. The gate can lose planted events. In the worst row (C6, −13.5 mV) 376 of 576 are found with the gate and 458 without it; the same gate rejects all 320 inserted rectangles, which are accepted without it. At zero offset in C5 and C6 the gate rejects no artifact and still finds fewer planted events (402 and 426 of 576, against 458). Two results below follow from arithmetic and check the code: an offset changes no slope decision when the candidates are held fixed or the gate is removed (at unit gain), and shifting the gate and the voltage threshold with the trace restores the voltage decisions.

## Question

A spike detector of the kind used here does two things. It first chooses candidate peaks: local maxima that are high enough and stand out enough from their surroundings. It then searches the 3 ms before each candidate for an onset, where either the voltage crosses −15 mV (voltage rule) or its time derivative crosses 30 mV/ms (slope rule). A count can change at either step. A threshold on dV/dt is one of the common ways to mark spike onset in intracellular recordings, and the measured onset depends on the value chosen [1]. Here the value is held at 30 mV/ms and the question is which step moves the count.

## Derivation

Add a constant b to a trace y(t).

- The derivative is unchanged, since d(y+b)/dt = dy/dt. So for a fixed candidate the slope rule must give the same decision and onset time.
- The prominence of a peak is its height above the higher of the two lowest points that separate it from higher ground [2]. Both heights shift by b, so the difference is unchanged.
- The height gate asks whether y_peak + b ≥ −40 mV, which is y_peak ≥ −40 − b. This comparison changes with b.

So an offset can move the slope count only through the gate. Shifting the gate and the voltage threshold by b along with the trace removes the effect. A gain is different: it scales derivative and prominence too.

A window limits the search for the two low points to a stretch around the peak [2]. A smaller stretch cannot give a lower base, so a windowed prominence is never larger than the whole-record one. A window can therefore remove a candidate and cannot make a new peak prominent enough.

## Method

The spike rules are those of the earlier work in this repository, unchanged: Gaussian smoothing of 0.06 ms, a 1.5 ms refractory time, 12 mV prominence. Four candidate rules cross the −40 mV gate (on, off) with the prominence window (whole record, ±5 ms).

The analysis code and [its protocol](SUITE.md) were fixed before the test settings were opened. The settings were chosen separately: seven conditions, C1 to C7, with inserted waveforms, offsets, gains, extra gate values (−44.5 and −36.5 mV), extra half windows (±2.3 and ±8.5 ms) and 64 seeds. Each trace holds nine planted events. The ninth is made small, so that it sits near the gate in most conditions. Five controls with 100 seeds each were written into the protocol: clean traces, noise alone, 20 mV and 40 mV rectangles, and a plateau shaped so that the two windows must disagree. All five behaved as written.

One repair was made after opening. The settings describe each waveform in words, and the loader was changed to transcribe them. No rule, limit or prediction changed.

An accepted event that matches a planted time within 0.5 ms counts as found. An accepted event that matches none and lies where an inserted rectangle or pulse stands is an artifact. Against a reference trace each event is retained, moved to another sample, replaced, lost or added. [The full table](suite/table.json) freezes these counts by condition, offset or gain, gate, window and onset rule, and [the event file](suite/events.csv.gz) gives every candidate with its state.

## Results

### The predictions

With candidates held fixed, offsets changed no slope decision in 6,656 comparisons, none of them an exact tie. Shifting gate and voltage threshold with the trace recovered the voltage decisions. Without the gate, no offset variant at unit gain replaced, lost or added a slope event. All three statements follow from the arithmetic above; they check the code more than the world. The 6,656 are repeated comparisons on the same 64 seeds, not independent trials.

### What the gate does

Slope rule, whole-record window, 64 traces per row. Each cell is planted events found (of 576) / artifacts accepted. No row has any other false positive.

| Condition | Offset (mV) | Gain | Gate at −40 mV | No gate |
|---|---:|---:|---:|---:|
| C1 | +0 | 1 | 458 / 0 | 458 / 0 |
| C1 | +7 | 1 | 458 / 0 | 458 / 0 |
| C1 | −8 | 1 | 457 / 0 | 458 / 0 |
| C2 | +0 | 1 | 394 / 0 | 458 / 0 |
| C2 | +8 | 1 | 439 / 0 | 458 / 0 |
| C2 | −11 | 1 | 386 / 0 | 458 / 0 |
| C2 | +13.5 | 1 | 458 / 0 | 458 / 0 |
| C3 | +0 | 1 | 458 / 0 | 458 / 0 |
| C3 | −9 | 1 | 458 / 0 | 458 / 0 |
| C3 | +9 | 1 | 458 / 0 | 458 / 0 |
| C4 | +0 | 1 | 402 / 0 | 458 / 320 |
| C4 | +12 | 1 | 458 / 58 | 458 / 320 |
| C5 | +0 | 1 | 402 / 320 | 458 / 320 |
| C5 | +12 | 1 | 458 / 320 | 458 / 320 |
| C5 | −12 | 1 | 383 / 0 | 458 / 320 |
| C6 | −13.5 | 1 | 376 / 0 | 458 / 320 |
| C6 | +0 | 1 | 426 / 320 | 458 / 320 |
| C6 | +6 | 1 | 458 / 320 | 458 / 320 |
| C7 | +0 | 0.83 | 444 / 0 | 449 / 0 |
| C7 | +0 | 1.17 | 433 / 0 | 498 / 0 |
| C7 | +8 | 0.83 | 449 / 0 | 449 / 0 |

![Planted events found and artifacts accepted in each row, with and without the gate.](suite/tradeoff.png)

In C2, where the ninth event is 18.6 mV above rest, +13.5 mV adds 1.00 slope spikes per trace with the gate and none without it. With the gate, +8 mV adds 0.70 per trace (95% bootstrap interval over the 64 seeds, 0.59 to 0.81) and −11 mV removes 0.125 (0.047 to 0.203). In C6, −13.5 mV removes 5.78 accepted events per trace (5.61 to 5.95), artifacts included. The seed is the unit, since events within a trace are not independent; the intervals for the other offsets are in the table file. In the C1 to C6 rows the slope rule without the gate finds 458 of 576 at unit gain. In the whole-record case the other 118 are 64 second members of a pair closer than the refractory time and 54 broad events whose slope stays under 30 mV/ms.

The gate protects in some rows and not in others. In C4 at zero offset it rejects all 320 pulses, at the price of 56 planted events. At +12 mV it lets 58 pulses through. In C5 and C6 at zero offset it rejects no artifact and still finds fewer planted events than no gate. It rejects all artifacts in C5 at −12 mV and C6 at −13.5 mV. Those two rows are also where it finds the fewest planted events in the table. None of these is a general rate: the sizes of the waveforms and the offsets decide which side of −40 mV each falls on.

![One trace of C6 before and after −13.5 mV.](suite/events.png)

*C6, one seed. Five of the six lost crosses are inserted rectangles and one is the weak planted event.*

The other gate values move the same boundary. In C4 at zero offset a −44.5 mV gate rejects all pulses and finds 439 planted events. In C6 at −13.5 mV the same gate lets 4 rectangles through. These values are reported, and none is proposed as better.

The voltage rule gave identical counts with and without the gate in every row. This too follows from the rule and checks the code: an accepted voltage event has to reach −15 mV before its peak, which is above every gate tried. Its counts still change with offset, because its own threshold is an absolute voltage. In C2 at −11 mV, 7 voltage events are replaced: one of a close pair drops out and the other, no longer inside the refractory time, takes its place.

### What a gain does

A gain changes slope events even without the gate. In C7, without the gate, the same traces at unit gain and no offset give 477 slope events. A gain of 0.83 loses 28 of them and 1.17 adds 21.

### The prominence window: still untested

In all 16,128 comparisons of a windowed rule with the whole-record rule at the same gate, the candidates were identical. These are 21 offset or gain variants, 64 seeds, four gate settings and three windows, so they repeat the same traces. This covers ±2.3, ±5 and ±8.5 ms. The suite therefore does not test the window. In the earlier simulation the windows agreed on every unaltered trace and differed by one slope event in one of 200 traces under a gain error. C3 has a broad hump intended to exercise it. The hump overlaps a neighboring event. It is a local maximum in all 192 traces and variants, but its prominence is 2.3 to 7.2 mV even over the whole record, under the 12 mV needed, so no window and no gate can make it a candidate.

The plateau control shows that the window can matter. Its event is accepted with the whole record and rejected in 100 of 100 traces at ±2.3 and at ±5 ms, and in none at ±8.5 ms, which reaches past the 8 ms plateau. That control was built to do this. It says nothing about how often real traces have such a shape.

## The recorded cell

These results are from the earlier work, on one mouse cell from DANDI 000020. They are measured data, and no person has labelled the spikes. In three sweeps the four candidate rules accept the same 105 slope events at offsets of −15, 0 and +15 mV; in four other sweeps of the same cell they accept 24; five sweeps without spikes give none. Repeated sweeps of one cell are not independent animals. The lowest smoothed peak accepted by the slope rule in those sweeps is at +11.9 mV, far above the gate, so they do not test it.

## Failures and limits

- No second recorded cell was available. That part of the planned test stays open.
- The suite does not test the window. On the recording the ±5 ms window removed a few candidates (105 against 107 in sweeps 20–22) and changed no accepted event.
- The separate calculation in `suite_check.py` covers the four frozen rules. It does not recompute the ±2.3 and ±8.5 ms windows, the −44.5 and −36.5 mV gates, the fixed-candidate comparisons or the counts of retained, moved, replaced, lost and added events.
- All suite traces are simulated, with planted events. A planted bump counts as a true event by construction; in a recording that is a judgement.
- The waveforms inserted here are not a sample of real artifacts. Inserted waveforms that shift the background, hum and noise have no artifact label of their own.
- The signal is intracellular. Nothing here is a statement about extracellular recordings.
- Smoothing is offline and looks ahead.
- Offsets are added to a finished trace. Amplifier limits are not simulated.
- The second calculation in `suite_check.py` shares the planted-trace generator and the settings with the analysis.

## What would change the conclusion

A slope event changing under an offset without the gate, at unit gain, would mean the derivation or the code is wrong. A recorded cell with small spikes near −40 mV and human labels could show whether the gate's losses matter in practice. Traces in which a windowed and a whole-record rule accept different events, from recordings or from a suite not built to force it, would test the window.

## Reproduce

From this directory with Python 3.13, after the [setup](NOTES.md#run-it), run

```sh
python suite.py
python suite_check.py
python suite_page.py
python -m unittest
```

[Open the interactive suite](suite/index.html) to compare the rules event by event.

## References

1. J. Platkiewicz and R. Brette, "A threshold equation for action potential initiation," PLoS Computational Biology 6(7), e1000850, 2010. https://doi.org/10.1371/journal.pcbi.1000850
2. `scipy.signal.peak_prominences` docstring, SciPy 1.16.3, read from the installed library (the function used here).
