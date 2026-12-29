# Which step changed the spike count?

Gate, window and onset rule on simulated traces and one mouse cell

## Six spikes, or seven?

![](figures/01-story.svg)

Fifteen millivolts were added to every sample.

## A slope detector still reads the voltage

![](figures/02-idea.svg)

The slope is unchanged. The height against the gate is not.

## The gate turns six into seven

![](figures/07-counts.svg)

Without the gate the slope count stays flat. The voltage rule has its own steps.

## The test: freeze the rules, then open the settings

![](figures/09-test.svg)

The order rests on the study's own record.

## The gate moves the count

![](figures/10-suite.svg)

C6 at −13.5 mV, unit gain. The gate kept 376 of 576 versus 458 without.

## Why: which side of the line

![](figures/11-margins.svg)

Each shape passes or fails by its height alone.

## It protects and it harms

![](figures/12-guard.svg)

The same pulse is kept out at rest and let in 15 mV higher.

## The window stayed untested

![](figures/16-window.svg)

16,128 comparisons chose the same candidates.

## One recorded cell

![](figures/19-cell.svg)

No person labelled these spikes. The counts show agreement, not accuracy.

## What to report with every spike count

- The gate, the prominence window and the onset rule.
- How near the weakest peak lies to the gate.
- The gain and the zero of the recording.
- Here the traces were simulated, apart from one mouse cell.
