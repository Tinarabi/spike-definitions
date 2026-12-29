# Notes: the earlier front page

This was the README before the report was written. The [current front page](README.md) is shorter. The detailed account of the suite that was the article is in [SUITE_RESULTS.md](SUITE_RESULTS.md).

**Simulated intracellular traces, one recorded mouse cell.**

**Not established, and where it fails.** The prominence window is untested by the suite. No second recorded cell was available, and the one recorded cell has no human labels. The gate can lose planted events. In the worst row (C6, −13.5 mV) 376 of 576 are found with the gate and 458 without it; the same gate rejects all 320 inserted rectangles, which are accepted without it. At zero offset in C5 and C6 the gate rejects no artifact and still finds fewer planted events (402 and 426 of 576, against 458).

Which step changes a spike count: the −40 mV candidate gate, the prominence window or the onset rule? On a suite of waveforms chosen separately from the frozen code:

- Without the gate, offsets at unit gain changed no slope event. This follows from the arithmetic, so it checks the code and finds nothing new.
- With the gate, +13.5 mV adds 1.00 slope spikes per trace in the condition with a weak event near the gate (C2), and none without it.
- In 16,128 comparisons a windowed rule and the whole-record rule chose the same candidates. A separate plateau control, built by hand to split them, does split them; it says nothing about how often real traces do.

[Article](article.md) · [Protocol](SUITE.md) · **[Interactive suite](suite/index.html)** (offline) · [Event table](suite/table.json)

```sh
python suite.py          # the suite, about 2 min
python suite_check.py    # separate recalculation, under 1 min
python suite_page.py     # page and figures
python -m unittest       # all tests; the page test needs node
```

## The offset observation

A slope detector ignores the absolute voltage. So why does adding a constant 15 mV make it count seven spikes instead of six?

![Two peaks from one simulated trace, before and after adding 15 mV. The slopes are identical. The slope rule gains the peak at 99.2 ms because it now passes the −40 mV candidate gate. The voltage rule gains a different peak at 38.2 ms, which now crosses −15 mV.](origins/offset.png)

**Because it first asks which peaks are worth testing, and that question uses the voltage.** The detector only looks at peaks above −40 mV. The offset lifts one weak peak over that line. Its slope was steep enough all along.

The voltage rule also goes from six to seven, but it gains a *different* peak, and for another reason. Equal counts and equal changes hide two separate causes.

In 200 new simulated traces, 15 mV adds 0.99 spikes per trace to the slope rule (95% interval 0.975 to 1.00). Each trace has one weak event planted just below the gate, so this shows the mechanism and not how often it happens. With that event at 10 or 35 mV instead of 21 the gain is 0.01 or none. All 198 come from below the gate. If candidates are chosen by how far a peak rises above its surroundings, the slope rule gains none, at any offset from −30 to +30 mV.

**[Open the comparison](origins/index.html)** in a browser. It needs no network. Move the offset, pick a peak and read why each rule kept or lost it.

## Is it the gate or the window?

The two candidate rules above differ in the height gate and in the window used for prominence. Crossed on 200 new simulated traces with a ninth event 20 mV above rest (mean smoothed peak −45.8 mV), 15 mV adds 1.00 slope spikes per trace with the gate and 0 without it. Both windows picked the same candidates in every unaltered simulated trace, so the simulation does not test the window. The effect is gone from 35 mV upward and nearly gone at 10 mV. With the candidates held fixed, offsets from −30 to +30 mV changed a slope decision in 0 of 105,600 comparisons.

The gate also buys something: at rest it rejects all 600 inserted 20 mV rectangles, and the slope rule without it accepts all 600. At 40 mV it lets them through as well. On the depolarized steps of the recorded sweeps without spikes, all 5 scored 20 mV rectangles pass the gate. [Design, tables and limits](FACTORS.md), [figure by event height](factors/sweep.png).

## In a real neuron

Three recorded sweeps from one mouse cell have 105 spikes, all well above −40 mV. The gate does no harm here. The offset still matters, for the voltage rule.

| Added offset (mV) | Slope rule | Voltage rule | Voltage onset minus slope onset (ms): median | Range over spikes with both |
|---:|---:|---:|---:|---:|
| −15 | 105 | 105 | 0.23 | 0.21 to 0.24 |
| 0 | 105 | 105 | 0.16 | 0.14 to 0.17 |
| +15 | 105 | 105 | 0.02 | −0.76 to 0.08 |
| +20 | 105 | 75 | −1.06 | −2.53 to 0.02 |
| +30 | 105 | 0 | undefined | undefined |

The 0.16 ms lead of the slope rule is therefore not a property of the cell alone. It depends on where zero volts was set. The small median at +15 mV is not agreement: for 36 of 105 spikes the voltage rule now fires first, because the slow rise before the spike already crosses −15 mV. At +20 mV this is so for 74 of the 75 that remain. At +30 mV the voltage sits above −15 mV throughout the 3 ms before each peak, so it never crosses it upward.

Four further sweeps from the same cell, one with a current step and three with slow ramps, not used before, behave the same way: 24 spikes for both rules at 0 mV, and 24 against 0 at +30 mV. Five sweeps without spikes give none with either rule. No person has labelled these spikes. The table shows agreement between rules, not accuracy.

## Run it

Python 3.13.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest            # all tests, under 1 min
python origins.py             # simulated part, about 15 s
python show.py                # figure and page
python factors.py --jobs 3    # gate and window factorial, about 2 min
python factors_check.py       # independent checks, under 1 min
```

The mouse recording (19.8 MB) is not included. To recompute its part, fetch it first:

```sh
mkdir -p local
curl -fL --max-filesize 20000000 https://api.dandiarchive.org/api/assets/293b402c-2217-4611-8e68-b66a6b7be3a1/download/ -o local/mouse.nwb
python origins.py local/mouse.nwb     # about 1 min
python measured.py local/mouse.nwb
python factors.py local/mouse.nwb --jobs 3
python factors_check.py local/mouse.nwb
```

`origins.py` refuses a file whose size or SHA-256 differs from [source.json](source.json).

## Limits

- **Dropping the gate has a price.** Three brief electrical glitches of 20 mV at rest are all counted as spikes by the slope rule without the gate. With the gate, none are at zero offset. At +15 mV the gate lets all of them in too. Neither candidate rule is simply better.
- **A wrong gain is different from an offset.** It changes slopes, so it can change the slope count even without the gate. A gain of 0.9 does so in 17 of 200 simulated traces, 1.1 in 41. In the mouse sweeps neither changes any count.
- The offset is added to the finished recording. An offset in the experiment can also push the signal into the amplifier's limit, which is not simulated. The file does not say whether a liquid junction potential was corrected.
- In the simulation a weak 21 mV bump counts as a true event because we planted it as one. In a recording, that is a decision for a person.
- One cell from one mouse. Its sweeps 10, 11 and 17 contain spikes too and were not analyzed here. Nothing here generalizes to other cells.

## The original comparison

Both rules count six spikes on the simulated sweep, but only five peaks coincide. That study is kept unchanged: [the threshold selector](index.html), [its results](results.json), [the derived mouse results](measured.json) and [the notebook](onsets.ipynb) with interspike intervals. Rebuild and check it with

```sh
python study.py
python -Xfrozen_modules=off check_notebook.py
```

[Protocol](DESIGN.md), written before the new runs, with later changes listed · [Methods and annotation instructions](methods.md) · [Simulated results](origins/simulated.json) · [Measured results](origins/measured.json)

Data: Allen Institute for Brain Science (2021), Patch-seq recordings from mouse visual cortex, version 0.210913.1639, [doi:10.48324/dandi.000020/0.210913.1639](https://doi.org/10.48324/dandi.000020/0.210913.1639), CC BY 4.0.
