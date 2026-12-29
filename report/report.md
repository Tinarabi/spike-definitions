# Which step changed the spike count?

Gate, prominence window and onset rule, tested on simulated intracellular traces and one recorded mouse cell

## Summary

![Drawing of the whole story. One simulated trace is counted twice, six spikes as built and seven with 15 mV added. Below, where the gate hurts, what holds and what stays open](figures/01-story.svg)

*Figure 1. The whole story. Schematic of one simulated trace and the findings of the study.*

A spike detector can count one more spike in a trace after nothing but a constant has been added to the voltage. This report asks which step of the detector does that. It examines three: a gate that skips peaks below −40 mV, the window in which a peak has to stand out from its surroundings, and the rule that times the onset of a spike.

The answer for the slope rule is the gate. **Without the gate, no offset at unit gain changed a slope event.** This follows from arithmetic, so it checks the code and discovers nothing. What the study adds is the size and the two sides of the gate's effect on a suite of simulated waveforms chosen apart from the frozen analysis code. The gate kept inserted false shapes out in some conditions and lost planted events in others. In C6 at −13.5 mV and unit gain, 376 of 576 planted events were found with the gate and 458 without it.

The prominence window stayed untested. In 16,128 comparisons the windowed rules and the whole-record rule chose the same candidates. One mouse cell was recorded data rather than simulation. No person labelled its spikes.

All suite traces are simulated. Nothing here concerns extracellular recordings.

## A scene and a trap

Two people count the spikes in one voltage trace. The first counts six. The second has the same trace with 15 mV added to every sample, as if the zero of the amplifier had been set differently, and counts seven. Both used the same program.

The trap is a sensible thought. A slope detector looks for a fast rise, and a constant added to a signal does not change how fast it rises. So the offset should not matter. The first half of that thought is right. The second half forgets that a detector often decides which peaks deserve a look before it looks at any slope, and that decision reads the absolute voltage.

A threshold on the slope of the membrane voltage is a common way to mark where a spike begins, and the measured onset depends on the threshold chosen [1]. Here the slope threshold is held at 30 mV/ms. The question is which step moves the count.

## The idea

![Drawing of a small peak below a gate line, then the same peak lifted above it by 15 mV, with the same steepness](figures/02-idea.svg)

*Figure 2. The idea. A constant slides the whole wave up. Its steepness stays, its height against the gate does not.*

The simulated trace of the scene carries nine planted events on a resting level of −65 mV with noise of 0.27 mV, sampled at 40 kHz. They differ on purpose: a small fast one, a broad one, a pair 1.1 ms apart and a weak one at the end. The weak one peaks at −44.7 mV after smoothing.

![Two traces of simulated voltage with the gate line, the lower one 15 mV higher, with a mark over each of nine planted events](figures/03-scene.svg)

*Figure 3. The scene, computed. Slope rule with the gate. A filled triangle marks a planted event that was counted, a circle one that was not. Simulated sweep 2. Data: [03-scene.csv](data/03-scene.csv).*

At zero offset the slope rule counts 6 of 9. It misses the broad event, whose slope stays under 30 mV/ms, the second event of the close pair, which falls in the dead time of 1.5 ms, and the weak event, which never passes the gate. An offset of 15 mV gives 7. The one new event is the weak one at 99.2 ms. The required offset is slightly above 4.7 mV.

### How one spike gets counted

![Drawing of four steps: smooth the trace, choose candidate peaks, look back for an onset, and count with a dead time](figures/04-detector.svg)

*Figure 4. The detector. The gate and the window sit in the second step, the two onset rules in the third.*

The trace is first smoothed with a symmetric Gaussian of 0.06 ms standard deviation, and its slope is taken by centred differences. Both look at samples after the point they decide about, so the whole analysis is offline.

A *candidate* is a local maximum that passes two tests. The *gate* asks that the peak reach −40 mV. The *prominence* test asks that it stand at least 12 mV above its surroundings. Prominence is the drop from the peak to the higher of the two lowest points on its two sides, each side searched until the trace rises above the peak or the window ends [2]. The window is either the whole record or 5 ms on each side.

For each candidate the program looks back at most 3 ms for an *onset*. The voltage rule asks where the voltage crosses −15 mV upward. The slope rule asks where the slope crosses 30 mV/ms. A candidate with no crossing is not counted, and no second spike is counted within 1.5 ms of an accepted one.

## What a constant can change

![Two panels. The voltage of the weak peak rises across the gate line when 15 mV is added. The two slope curves lie on top of each other](figures/05-slope.svg)

*Figure 5. The weak peak, as built and with 15 mV added. Left: voltage and the gate. Right: slope and the onset level. Data: [05-slope.csv](data/05-slope.csv).*

Add a constant $b$ to a trace $v(t)$. Then

$$
\frac{d}{dt}\bigl(v(t)+b\bigr)=\frac{dv}{dt}.
$$

The left side is the slope of the shifted trace and the right side the slope of the original. The constant has dropped out. A fixed candidate therefore gets the same slope decision and the same onset time.

The prominence of a peak is a difference between two heights of the same trace, so $b$ cancels in it too. The gate is a comparison with a fixed number:

$$
v_{\mathrm{peak}}+b\ge -40\ \mathrm{mV}.
$$

Here $v_{\mathrm{peak}}$ is the height of the smoothed peak. The inequality says that a shift of the trace upward is the same as a gate moved downward. The voltage rule compares with a fixed number as well, its −15 mV.

![Drawing of four quantities under an added constant. Peak height against the gate and voltage against the onset line change. Prominence and slope stay](figures/06-shift.svg)

*Figure 6. What a constant moves. It follows that a slope count can change under an offset only through the gate.*

It follows that shifting the gate and the voltage threshold together with the trace restores every voltage decision. A gain error is different. A gain multiplies height, prominence and slope together.

A window can only limit the search for the two low points. A smaller stretch cannot give a lower base, so a windowed prominence is never larger than the whole-record one. A window can remove a candidate and cannot create one.

![Two step plots of spikes counted against the offset. The slope count with the gate steps from 6 to 7 near plus 5 mV, without the gate it stays flat. The voltage count has many steps](figures/07-counts.svg)

*Figure 7. Spikes counted in the simulated sweep, every 0.5 mV from −30 to +30 mV. Made for this report with the study's code, and checked against the saved counts every 5 mV. Data: [07-counts.csv](data/07-counts.csv).*

The voltage rule also goes from six to seven at +15 mV. It gains a different event, the small fast one at 38.2 ms, whose peak of −23.7 mV was a candidate all along and now crosses −15 mV. Two equal counts and two equal changes hide two separate causes.

## How much it depends on the weak peak

In 200 new simulated traces, adding 15 mV gave the slope rule 0.99 more spikes per trace (95% interval 0.975 to 1.00) and the voltage rule 0.89. Of the gained slope spikes, 198 had been below the gate. Without the gate, or with the candidates of the original trace held fixed, the slope rule gained none at any offset from −30 to +30 mV. Across 2,400 pairs of trace and nonzero offset, the set of slope events changed in 1,748 with the gate.

Those traces were built with a weak event just under the gate. The size of the gain says nothing about how often a real cell has one. A second set of 200 traces at each of eleven heights shows the dependence.

![Slope spikes added per trace by 15 mV against the height of the ninth event. With the gate the curve rises to 1 at 20 mV and falls to zero at 35 mV. Without the gate it is zero throughout](figures/08-height.svg)

*Figure 8. Slope spikes added per trace by +15 mV. Bars are 95% bootstrap intervals over 200 simulated traces. Data: [08-height.csv](data/08-height.csv).*

The gain is 0.01 for an event 10 mV above rest, 0.93 at 15, 1.00 at 20, 0.61 at 25, 0.10 at 30 and none from 35 mV upward. The offset acts only on peaks within reach of the line. At 20 mV the mean smoothed peak of the ninth event sits at −45.8 mV. An offset of −15 mV is the other direction: summed over all heights the slope rule with the gate loses 1,493 of 14,766 detections.

With the candidates fixed, the slope decision changed in 0 of 105,600 comparisons. The two windows chose the same candidates in every unaltered trace of this set.

## The test

![Drawing of the procedure: freeze the rules, open settings chosen apart from them, build the traces, run four candidate rules and two onset rules, sort the accepted events, and try to disprove three predictions](figures/09-test.svg)

*Figure 9. How the suite works. The predictions could only fail through an error. The sizes of the effects were open.*

The sweep above was found first and studied afterwards, so it cannot test anything. The suite does. The spike rules and a protocol with predictions and controls were written and frozen. Then settings chosen separately from the analysis code were opened. The order of these two steps rests on the study's own record. The version history does not show it.

### What the settings contain

Each of seven conditions has 64 seeds and nine planted events. The ninth event is made small, with a height that differs between conditions.

| Condition | Ninth event above rest (mV) | Inserted | Offsets (mV) or gains |
|---|---:|---|---|
| C1 | 47 | nothing | 0, +7, −8 |
| C2 | 18.6 | nothing | 0, +8, −11, +13.5 |
| C3 | 23.5 | raised plateau 16.5 mV, broad hump 19 mV | 0, −9, +9 |
| C4 | 22.5 | five two-sided pulses of 29 mV | 0, +12 |
| C5 | 22.5 | five sharp rises of 44 mV with a decay | 0, +12, −12 |
| C6 | 26 | five rectangles of 33 mV, 0.35 ms | 0, −13.5, +6 |
| C7 | 21.8 | hum of 3.4 mV at 170 Hz, extra noise | gain 0.83, 1.17, and 0.83 with +8 |

The settings also name extra gate values of −44.5 and −36.5 mV and extra half windows of 2.3 and 8.5 ms. They are reported as sensitivity and never used to pick a rule.

### Controls written in advance

A test without a case that must fail and a case that must pass shows nothing. The protocol fixed five controls with 100 seeds each, and all behaved as written.

| Control | Had to happen |
|---|---|
| noise only | no accepted event under any rule |
| planted trace, nothing inserted | no false positive |
| three rectangles of 20 mV | the gate rejects all, without it at least 99% pass |
| three rectangles of 40 mV | every rule accepts at least 99% |
| one built plateau | whole record accepts, ±5 ms rejects |

With nothing inserted the gate already costs something. In the clean control it found 616 of 900 planted events and 715 without the gate.

### Predictions and what would have refuted them

With the candidates held fixed, an offset changes no slope decision and no slope onset. With the gate and the voltage threshold shifted along with the trace, every voltage decision returns. Without the gate, an offset at unit gain replaces, loses or adds no slope event. A single failure of any of these would have meant an error in the code or in the reasoning.

An accepted event within 0.5 ms of a planted time counts as *found*. An accepted event that matches none and lies on an inserted shape is an *artifact*. Against a reference trace each event is retained, moved, replaced, lost or added.

### Changes after the settings were opened

The settings describe each waveform in words where the loader expected a formula. The loader was changed to transcribe them, tied to the exact sentences. At that point only the settings file had been seen. No rule, limit, prediction or setting changed. Two differences from the protocol are recorded. The frozen code counts an accepted event as an artifact with a margin of 0.5 ms around the inserted shape, which the protocol had not said, and no other extra event would change class without it. The settings asked for the extra gates and windows one at a time, and the frozen grid crosses all of them.

A second program in `suite_check.py` recomputes the four frozen rules with its own code and agrees on every trace. It does not recompute the extra gates and windows, the fixed-candidate comparisons or the counts of moved, replaced, lost and added events. It shares the trace generator and the settings with the analysis.

## What happened

All three predictions held. With fixed candidates, offsets changed no slope decision in 6,656 comparisons, none of them an exact tie. These are repeated comparisons on the same 64 seeds, not independent trials.

![Rows for each condition and offset with planted events found and inserted shapes counted, with and without the gate](figures/10-suite.svg)

*Figure 10. Slope rule, whole-record window. Left: planted events found of 576. Right: inserted shapes counted. No row has any other false positive. Data: [10-suite.csv](data/10-suite.csv).*

In the C1 to C6 rows the slope rule without the gate finds 458 of 576 at unit gain, in every row. The other 118 are 64 second members of a pair closer than the dead time and 54 broad events whose slope stays under 30 mV/ms. The gate moves the count. In C2, where the ninth event is 18.6 mV above rest, +8 mV adds 0.70 spikes per trace with the gate (95% bootstrap interval 0.59 to 0.81), +13.5 mV adds 1.00, and −11 mV removes 0.125 (0.047 to 0.203). In C6, −13.5 mV removes 5.78 accepted events per trace (5.61 to 5.95), artifacts included. The seed is the unit of these intervals, since events within one trace are not independent.

The voltage rule gave identical counts with and without the gate in every row. This too follows from the rule: an accepted voltage event has to reach −15 mV before its peak, which is above every gate tried. Its counts still change with the offset, because its own line is fixed.

![Peak heights of the weak planted events and of the inserted shapes, per condition and offset, on either side of the gate line](figures/11-margins.svg)

*Figure 11. Where each shape lands. One dot per simulated event or inserted shape, 64 seeds. Data: [11-margins.csv](data/11-margins.csv).*

Figure 11 explains these rows. The two-sided pulses of C4 sit at about −52.1 mV at rest, so the gate keeps all of them out. An offset of +12 mV puts them on the line, and the gate lets 58 through. The sharp rises of C5 sit at about −36.4 mV and pass the gate at rest. The weak event of C6 straddles the line at zero offset, with a median of −40.0 mV, which is why 426 of 576 events are found there and not 458.

## Where it breaks

![Drawing of three cases. A false pulse under the gate is kept out. Shifted up it is counted. A weak planted event shifted down is lost](figures/12-guard.svg)

*Figure 12. The gate judges height. The same rule helps and harms, depending on the level.*

### The gate protects and harms

In the control with 20 mV rectangles at rest the gate accepts none and the rule without it accepts all 300. In the same control 15 mV higher the gate lets all 300 through. In the earlier factorial at rest the gate rejects all 600 inserted 20 mV rectangles and at 40 mV it lets them through. The protection depends on the level of the recording.

In C4 at zero offset the gate rejects all 320 pulses at the price of 56 planted events. In C5 and C6 at zero offset it rejects no artifact and still finds fewer planted events (402 and 426 of 576, against 458). It rejects every artifact in C5 at −12 mV and in C6 at −13.5 mV, and those two rows are also where it finds few planted events. Across the unit-gain rows the gate cost up to 82 of the planted events. None of these is a general rate. The sizes of the waveforms and the offsets decide which side of −40 mV each falls on.

![One trace of condition C6 as built and 13.5 mV lower, with marks for planted events found and missed and inserted rectangles counted](figures/13-c6.svg)

*Figure 13. One simulated seed of C6. A filled triangle is a planted event counted, a circle one not counted, a cross an inserted rectangle counted. Data: [13-c6.csv](data/13-c6.csv).*

In the trace shown, five of the six accepted events that the shift removes are inserted rectangles and one is the weak planted event.

### Another gate value does not end the trade

![Planted events found and inserted shapes counted against the gate value, for two conditions](figures/14-gates.svg)

*Figure 14. Other gate values and no gate, whole-record window, slope rule. Data: [14-gates.csv](data/14-gates.csv).*

In C4 at zero offset a gate of −44.5 mV rejects all pulses and finds 439 planted events, more than the 402 at −40 mV. In C6 at −13.5 mV the same gate lets 4 rectangles through. A gate of −36.5 mV finds fewer planted events in both. Only removing the gate finds all 458, and then every one of the 320 inserted shapes counts. These values are reported and none is proposed as better.

### A wrong gain is not an offset

![Slope events gained and lost in condition C7 at two gains, with and without the gate](figures/15-gain.svg)

*Figure 15. Condition C7, slope rule, against the same traces at unit gain and no offset. Data: [15-gain.csv](data/15-gain.csv).*

A gain stretches the slopes, so it can move an event across the onset level with no gate involved. In C7 without the gate the traces give 477 slope events at unit gain. A gain of 0.83 loses 28 of them and 1.17 adds 21. In the 200 earlier traces a gain of 0.9 changed the slope count without the gate in 17 and a gain of 1.1 in 41.

### The window stayed untested

![Drawing of a plateau with a short overshoot. Over the whole record the peak stands 37.2 mV above the surroundings, inside 5 ms only 7.3 mV](figures/16-window.svg)

*Figure 16. The control built to split the windows. The window ends on the flat shelf, the whole record does not.*

In 16,128 comparisons of a windowed rule with the whole-record rule at the same gate, the candidates were identical. These are 21 offset or gain variants, 64 seeds, four gate settings and three windows, so they repeat the same traces. The protocol had said in advance that without one differing trace the window counts as untested, whatever the plateau control shows.

Condition C3 has a broad hump meant to exercise the window. It overlaps a neighbouring event. It is a local maximum in all 192 traces and variants, but it stands only 2.3 to 7.2 mV high even over the whole record, under the 12 mV needed, so no window and no gate can make it a candidate.

![The smoothed plateau with the two bases of its prominence marked](figures/17-plateau.svg)

*Figure 17. The plateau control, first control seed. Data: [17-plateau.csv](data/17-plateau.csv).*

The control shows that a window can matter. Its event is accepted with the whole record and rejected in 100 of 100 traces at ±2.3 and at ±5 ms, and in none at ±8.5 ms, which reaches past the 8 ms plateau. It was built to do this and says nothing about how often real traces have such a shape.

## The recorded cell

The recording is one mouse visual cortex cell from the Patch-seq data of the Allen Institute for Brain Science (2021), DANDI 000020, version 0.210913.1639 ([record](https://doi.org/10.48324/dandi.000020/0.210913.1639), licence CC BY 4.0). No person has labelled its spikes, so the counts show agreement between rules and not accuracy.

![The voltage of one recorded sweep with a mark over each counted spike and the gate line far below the peaks](figures/18-recorded.svg)

*Figure 18. Sweep 20, drawn as the range of the voltage in each 2 ms bin. Data: [18-recorded.csv](data/18-recorded.csv).*

In three sweeps all four candidate rules accept the same 105 slope events at offsets of −15, 0 and +15 mV, and at gains 0.9 and 1.1. In four other sweeps of the same cell they accept 24, and five sweeps without spikes give none. Across the unaltered sweeps the lowest smoothed peak accepted by the slope rule is at +11.9 mV, far above the gate, so the recording does not test the gate. The ±5 ms window removes a few candidates, 105 against 107, and no accepted event.

The offset still matters for the voltage rule.

![Spikes counted in three sweeps against the offset. The slope rule stays at 105, the voltage rule falls to 75 at plus 20 and to none at plus 30](figures/19-cell.svg)

*Figure 19. The recorded cell under added offsets, gate on, whole-record window. Data: [19-cell.csv](data/19-cell.csv).*

The voltage rule counts 104 at −30 mV, 105 from −25 to +15, 75 at +20, 2 at +25 and none at +30. At +30 mV the voltage sits above −15 mV for the whole 3 ms before each peak, so it never crosses it upward. In the four other sweeps it also counts none at +30. Sweeps without spikes had rectangles added to them. The slope rule accepted all 5 scored ones of both heights under all four rules. These are recordings with added artificial transients, not recorded artifacts.

![Median and range of the voltage onset minus the slope onset against the offset](figures/20-lag.svg)

*Figure 20. Onset of the voltage rule minus onset of the slope rule, per spike with both. Dot: median. Bar: least to most. Data: [20-lag.csv](data/20-lag.csv).*

At zero offset the slope rule leads by a median of 0.16 ms (0.14 to 0.17). This lead is not a property of the cell alone. It is 0.23 ms at −15 mV and 0.02 ms at +15 mV. The small median at +15 mV is not agreement: for 36 of 105 spikes the voltage rule now fires first, because the slow rise before the spike already crosses −15 mV. At +20 mV this is so for 74 of the 75 spikes that remain.

## What failed and what is open

The planned second recorded cell was not available. That part of the test stays open, and nothing here generalizes from one cell.

The suite did not test the window, although one condition was built to do so.

The gate cost the slope rule 82 planted events in C6 at −13.5 mV and unit gain. In C5 and C6 at zero offset and unit gain it cost events while rejecting no artifact.

The planted bumps count as true events by construction. In a recording that is a judgement for a person. The inserted waveforms are not a sample of real artifacts, and hum and noise have no artifact label.

The offset is added to a finished trace. An offset in an experiment can also push the signal into the limit of an amplifier, which is not simulated. The file of the recording does not say whether a liquid junction potential was corrected.

The signal is intracellular. Smoothing looks ahead, so nothing here applies to a detector that has to decide in real time.

Other stresses on the earlier traces, such as broadening, a slow drift and brief glitches, are listed in the [methods](../methods.md). The glitches are the case where the two rules disagree most. With the gate the slope rule accepts 6.12 events per trace and without it 10.11. At +15 mV both give 10.11.

## What to do with it

Report the gate, the prominence window and the onset rule with each spike count. Where a peak sits near the gate, say how near. A count that moves when the zero is shifted by a few millivolts is telling where a line was drawn.

A slope event that changes under an offset without the gate, at unit gain, would mean that the derivation or the code is wrong. A recording with small spikes near −40 mV and human labels could show whether the losses of the gate matter in practice. Traces in which a windowed and a whole-record rule accept different events, from recordings or from a suite not built to force it, would test the window.

## How to check it

With Python 3.13 and the packages in [requirements.txt](../requirements.txt), from the folder of the study:

```sh
python -m unittest           # all tests
python report/quoted.py --check
python report/figures.py
```

`python suite.py` reruns the suite, `python suite_check.py` the second program. Both write results, so use a copy. The recording is not part of the folder, and the [README](../README.md) says how to fetch it. The [live experiment](experiment.html) lets a reader drag a trace past the gate. The [data dictionary](data/DATA.md) explains every table, the [suite account](../SUITE_RESULTS.md) gives the protocol's results in one place and the [protocol](../SUITE.md) is unchanged.

## References

1. J. Platkiewicz and R. Brette, "A threshold equation for action potential initiation," PLoS Computational Biology 6(7), e1000850, 2010. https://doi.org/10.1371/journal.pcbi.1000850
2. `scipy.signal.peak_prominences` documentation, SciPy 1.16.3.
3. Allen Institute for Brain Science (2021), Patch-seq recordings from mouse visual cortex, DANDI 000020, version 0.210913.1639. CC BY 4.0.

\newpage

## The study on one page

![A map. The central question leads to the gate, the window, the onset rule and a wrong gain](figures/21-closing.svg)

*Figure 21. The whole study on one page.*

- **The gate.** For the slope rule at unit gain it is the step through which an offset acts. It kept some inserted shapes out and lost some planted events.
- **The window.** The suite never made it matter, so it stays untested. One built control shows that it can.
- **The onset rule.** The voltage rule compares with a fixed voltage and changes with an offset even where the gate plays no part.
- **The gain.** A wrong gain stretches the slopes and can change a count with no gate at all.
- **The evidence.** The suite is simulated. One cell was recorded, it has no human labels and its peaks do not test the gate.
