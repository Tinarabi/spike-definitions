# Candidate and onset protocol

Written after reproducing the offset observation and before running any new rule on any trace. The original benchmark, its thresholds and its outputs stay as they are.

## Starting observation

Adding 15 mV to simulated sweep 2 changes no derivative. Yet the slope rule goes from six accepted spikes to seven, and so does the voltage rule. The shared pool of candidate peaks goes from eight to nine.

## Question

A detector first chooses candidate peaks and then looks for an onset before each one. When a count changes, which step changed it?

## Fixed parameters

Taken from the original analysis: Gaussian smoothing 0.06 ms, onset at −15 mV or 30 mV/ms, search 3 ms back, 1.5 ms refractory time per rule (the earlier spike wins), analysis from 3 ms after the stimulus onset. These are never retuned.

**Rule A, original.** A local maximum of the smoothed trace, at least −40 mV, with at least 12 mV prominence.

**Rule B, no absolute voltage.** A local maximum with at least 12 mV prominence measured inside ±5 ms. No height condition. The refractory policy is the same as for A and acts at the same step. A and B therefore differ only in how a peak becomes a candidate. The 12 mV comes from the original rule.

**Frozen.** The candidates of rule A at zero offset, with their search windows, are kept as fixed sample numbers. Only the onset step sees the changed trace.

## Where an event is lost

Every local maximum with at least 3 mV prominence inside the analysis window enters a pool. That is about ten times the noise after smoothing. For each rule each pool member ends in exactly one class:

1. not a candidate, below −40 mV
2. not a candidate, prominence too small
3. candidate, threshold never crossed in the search window
4. candidate, inside the refractory time of an accepted spike
5. accepted

Classes 1 and 2 are candidate losses. Class 3 is a threshold miss. Planted events that have no pool member at all are counted separately.

## Data

- **Simulated.** The original sweeps 2–4. Then 200 new traces, seeds 1000–1199, with the nine original shapes, a common time shift of 0–2 ms, and independent 10% changes of height and width. Truth is the planted peak time. Tests use seeds 5000 and up. Attacks use 9000 and up.
- **Measured.** One mouse cell from DANDI 000020, published version 0.210913.1639, file checked by SHA-256. Sweeps 20–22 as before. Held-out sweeps of the *same cell*, never opened with these rules before: 18, 32, 33 and 34. Sweeps 12–16 have current steps where the recorded voltage stays below −35 mV, and serve as a measured negative control. No person has labelled any of them. Measured results are agreement between rules, never accuracy.

## Stress cases

Offsets from −30 to +30 mV in 5 mV steps. A drift of ±0.2 mV/ms. Slope thresholds of 20 and 40 mV/ms. Broadening by a Gaussian of 0.15 and 0.3 ms standard deviation, applied to the noise-free simulated trace and to the measured trace. Sampling reduced to a half and a quarter with the original anti-aliasing filter. Three extra slow 15 mV bumps (standard deviation 3 ms) that are not events. For each case report counts, losses by class, paired onset differences and spike timing.

## Main contrast

Change in accepted slope-rule count when the offset goes from 0 to +15 mV, per trace, on the 200 new traces: rule A against rule B. The interval is a bootstrap over traces.

**Falsified if** rule B with the slope threshold changes any accepted event at any offset, or if the new slope event under rule A is already a candidate at zero offset. In the second case the explanation by candidate selection is wrong.

## Tolerances

- Offsets must leave the derivative unchanged to 10⁻⁹ mV/ms everywhere, edges included. Rounding at 100 mV and 40 kHz is of order 10⁻¹².
- Slope onsets of frozen candidates must agree to 10⁻⁶ ms across offsets, 1/25000 of a sample.
- Peak matching keeps the original ±0.5 ms.
- A separate implementation (direct convolution, explicit prominence walk, linear search for the crossing) must give identical candidates and onsets to 10⁻⁶ ms.

## Controls

- Negative: the measured quiet sweeps and noise alone should give no accepted spike at zero offset.
- Positive: the voltage rule must change with offset even for frozen candidates.

## Deviations

- **Slow bumps did not behave as expected.** They were meant to show what rule B wrongly lets in. The ±5 ms window keeps them out, so they add no false candidate. Under rule A they lift the weak event over −40 mV in some traces.
- **A glitch case was added after that result**, because no planned case showed a cost of dropping the voltage gate. It adds three rectangular artifacts of 20 mV and 0.15 ms at rest. They are not events. The first placement put one of them on top of the weak event in some traces. They now sit at 31, 45 and 84 ms, away from every planted event.
- The drift is capped at 100 ms, so that it adds at most 20 mV on the long measured sweeps too.
- The first tests of the warning filter and the case list changed code before the first full run. No threshold was changed at any time.
- **Added after an independent check.** Peaks outside the frozen list were labelled as small bumps from +5 mV on. They now have their own class. No count of accepted events changed. New runs: gain 0.9 and 1.1, glitches at +15 mV, five heights of the weak event, and the range of onset differences in the mouse sweeps. The first text claimed an effect of gain without a run, gave the gate's protection from glitches without its range, and left out the onset differences at +20 mV.
