# The line a spike has to cross

A study of how spikes are counted, on simulated voltage traces with a note on one recorded mouse cell.

Two people count the spikes in the same recording of a nerve cell. One reports six. The other, whose copy differs only by 15 mV added to every sample, reports seven. They used the same program with the same settings. Nothing in the shape of any peak had changed.

This article is about where the seventh spike came from. The traces in most of it are simulated, which has one advantage: every event in them was put there on purpose, so it is known which ones a count has missed.

![Two panels of a simulated voltage trace with a dashed gate line. In the lower one the trace is 15 mV higher and one more peak is marked as counted](report/figures/a03-scene.svg)

*The same nine planted events, counted before and after an offset. A filled triangle marks a counted event and a circle a missed one.*

## A detector in two moves

A spike is a brief, large rise of the voltage across a cell membrane. To count spikes, a program usually works in two moves. First it chooses which bumps of the trace deserve a look. Here a bump qualifies if its top reaches −40 mV, a threshold called the *gate*, and if it stands at least 12 mV above its surroundings. Then, for each qualifying peak, the program looks a few milliseconds back for the moment the spike began.

That moment can be defined by the voltage itself, as the time it crosses −15 mV, or by its rate of rise, as the time the slope crosses 30 mV per millisecond. The second choice seems safer. If the zero of the instrument is set wrongly, every voltage in the recording is off by the same amount, but no slope is. A threshold on the slope is a common way to mark onset, and the measured onset depends on its value [1].

The reasoning is sound and incomplete. Adding a constant $b$ to a trace $v(t)$ leaves its derivative alone,

$$
\frac{d}{dt}\bigl(v+b\bigr)=\frac{dv}{dt},
$$

so the second move gives the same answer. The first move does not, because the gate asks whether $v_{\mathrm{peak}}+b$ reaches −40 mV. A weak peak that stops at −44.7 mV is never examined. The required shift is slightly above 4.7 mV. Once the peak passes the gate, it is examined, and its slope was steep enough all along.

![Spikes counted against the added voltage. One step in the slope count with the gate, none without it, several steps in the voltage count](report/figures/a07-counts.svg)

*The count in the same trace as the offset is varied. Dashed: no gate.*

The voltage rule also goes from six to seven at 15 mV. It gains a different peak, a small fast one that passed the gate from the start and now reaches −15 mV. Equal counts hide two causes.

## Putting the rule on trial

A trace that was noticed because it behaves oddly cannot test anything. So the spike rules were frozen, a protocol was written with its predictions and controls, and only then were test settings opened, chosen apart from the analysis code. They describe seven conditions with 64 traces each: different heights for the weak event, offsets, a wrong gain, and shapes that are not spikes, such as brief pulses and rectangles.

Three statements were predicted and all held. With the same candidates, an offset changes no slope decision. If the gate and the voltage threshold move with the trace, every voltage decision returns. Without the gate, an offset at unit gain changes no slope event. All three follow from arithmetic. They show that the program does what its equations say, and nothing about the world.

The open questions were sizes. How much does the gate change a count, in which direction, and is it worth its cost?

![Planted events found and inserted shapes counted in every condition, with and without the gate](report/figures/a10-suite.svg)

*Each row is one condition and offset. Filled: with the gate. Open: without it. Slope rule, simulated.*

## What the gate buys, and what it costs

The gate has a purpose. Electrical glitches can be fast enough to satisfy any slope threshold, and a small one that does not reach −40 mV is turned away at the door. In one condition it rejected every inserted pulse, which the rule without a gate counted to the last one.

The price is that the gate also turns away weak events. In C6 with rectangles inserted, an offset of −13.5 mV and unit gain, the slope rule with the gate found 376 of 576 planted events and the rule without it 458. In C5 and C6 at zero offset and unit gain, the gate let every false shape through and still lost planted events.

Both effects have one explanation. The gate judges height and nothing else, so what it does to a shape depends on which side of one line that shape happens to sit.

![Heights of weak events and inserted shapes on either side of the gate line, for several conditions](report/figures/a11-margins.svg)

*The highest point of each simulated weak event and inserted shape. Everything left of the line is rejected.*

A recording whose baseline has drifted by ten millivolts has in effect a different gate. Removing the gate does not solve the problem either. It moves the whole burden of rejecting artifacts to the tests that follow, and here they did not carry it.

## A question the test did not answer

The other setting of the first move is the window: whether a peak must stand out from the whole record, or only from the 5 ms on either side. In 16,128 comparisons the two choices picked exactly the same candidates. That is not evidence that the window is harmless. It means that the test never created a case where it could matter.

A shape built for the purpose does separate them. It is a fast rise with a small overshoot, held flat for 8 ms. Measured over the whole simulated record the overshoot stands far above the resting level. Within 5 ms of its top the trace never comes back down, so the same overshoot stands only on the shelf.

![A plateau with two vertical arrows showing how far its peak stands above the surroundings in the whole record and within 5 ms](report/figures/a17-plateau.svg)

*One hand-built control. The shaded band is the window.*

## A real cell

One recorded cell from a mouse, from a public archive [2], gives a view of real spikes, though without anyone's judgement of which bumps are spikes. In three sweeps the slope rule counted 105, with or without the gate, and at every offset tried. In these sweeps the peaks of the accepted slope events were well above −40 mV.

The voltage rule did not fare so well. Lifted by 20 mV it counted 75. At 30 mV it counted none, because the voltage no longer dipped below −15 mV before the peaks and so never crossed it. The slope rule had led the voltage rule by 0.16 ms at no offset. Under a large enough offset the order reverses, and the lead turns out to belong partly to where zero was set.

![Spikes counted in three recorded sweeps as the offset is varied](report/figures/a19-cell.svg)

*The recorded cell. Blue: slope rule. Black: voltage rule.*

## What to take from it

A spike count is the answer to a question with several settings, and three of them are easy to leave out of a methods section: the gate, the window and the onset rule. They should be written beside the count. Where the weakest spikes of a preparation lie near the gate, the count will follow the baseline, and it is worth saying how near they lie.

The limits are plain. The suite is simulated, with events that are true because they were planted. One recorded cell was used, with no human labels. No statement here concerns extracellular recordings, and none says how often weak peaks lie near a gate in real data.

The [technical report](report/report.md) gives every step, the [detailed account of the suite](SUITE_RESULTS.md) every row, and the [live experiment](report/experiment.html) lets the reader drag a trace across the gate.

## References

1. J. Platkiewicz and R. Brette, "A threshold equation for action potential initiation," PLoS Computational Biology 6(7), e1000850, 2010. https://doi.org/10.1371/journal.pcbi.1000850
2. Allen Institute for Brain Science (2021), Patch-seq recordings from mouse visual cortex, DANDI 000020, version 0.210913.1639. https://doi.org/10.48324/dandi.000020/0.210913.1639. CC BY 4.0.
