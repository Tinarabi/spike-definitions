# Adding a constant can add a spike

Simulated intracellular traces and one recorded mouse cell. Which step of a spike detector moves the count?

**The setting.** A detector first picks candidate peaks: at least −40 mV (the gate) and standing out by 12 mV. It then looks back for an onset where the slope of the voltage crosses 30 mV/ms. Adding a constant to the voltage leaves every slope as it was.

**The finding.** The gate decides. In one simulated trace, 15 mV added turns six counted spikes into seven, because a weak peak passes the gate. Without the gate no offset at unit gain changed a slope event, which follows from arithmetic and checks the code. On a suite of 64 traces per condition, the gate kept inserted false shapes out in some conditions and lost planted events in others. In C6 at −13.5 mV and unit gain, the slope rule with the gate found 376 of 576 planted events, against 458 without it.

![](figures/a10-suite.svg){height=42%}

*Planted events found and inserted shapes counted, with the gate (filled) and without it (open). Simulated, slope rule.*

**Not established.** The prominence window was not tested by the suite: 16,128 comparisons chose the same candidates. One hand-built plateau separates them. One cell was recorded, with no human labels, and no second cell was available. In the unaltered sweeps the accepted slope events peaked well above the gate.

**The other rule.** The voltage rule reads a fixed line at −15 mV. In three recorded sweeps it counts 105 spikes at zero offset, 75 at +20 mV and none at +30 mV.

**What to do.** Report the gate, the window and the onset rule with each spike count.
