**Cellular electrophysiology** · [Article](article.md) · [PDF](report/article.pdf) · [Figure data](report/data/) · [Download ZIP](https://github.com/Tinarabi/spike-definitions/archive/refs/heads/main.zip)

# One voltage trace, two spike counts

A voltage shift leaves every slope intact. It can still change which peaks reach the slope detector. The comparison uses simulated traces and one recorded mouse cell.

![A simulated voltage trace counted twice. As built, six planted events are counted. With 15 mV added, seven are](report/figures/a03-scene.svg)

> **Try it yourself** · Extract the [ZIP](https://github.com/Tinarabi/spike-definitions/archive/refs/heads/main.zip) and open `report/experiment.html` in a browser. Add 15 mV to the example trace and look for the seventh event. Follow that peak through the voltage gate.

[Check the results](#check-the-results) · [Full report](report/report.pdf)

## What the experiment shows

The slopes are unchanged by the constant. The detector skips peaks below a −40 mV *gate* before it looks at any slope, and the constant lifts a weak peak over that line.

- Without the gate, no offset at unit gain changed a slope event. This follows from arithmetic, so it checks the code and finds nothing new.
- In C6 at −13.5 mV and unit gain, the slope rule with the gate finds **376 of 576 planted events, against 458 without it.** The same gate rejects all 320 inserted rectangles there.
- The prominence window is untested by the suite: 16,128 comparisons chose the same candidates.
- The voltage rule has a fixed line of its own. In three recorded sweeps it counts 105 spikes at zero offset and none at +30 mV.
- The suite is simulated. One cell was recorded, with no human labels.

[![The live experiment: a waveform that can be dragged past the gate while three counters update](report/figures/experiment.jpg)](report/experiment.html)

**[Play with it](report/experiment.html)** · [read the article](article.md) · [technical report (PDF)](report/report.pdf) · [one-page summary (PDF)](report/summary.pdf) · [slides (PDF)](report/slides.pdf) · [all figures and data](report/README.md)

*Download `experiment.html` and open it. It needs no server and no network.*

## The gate protects and harms

![Planted events found and inserted shapes counted per condition, with and without the gate](report/figures/a10-suite.svg)

Filled dots are with the gate, open ones without. Which side of −40 mV a shape lands on decides what happens to it, so an offset in the recording changes the answer.

## On a recorded cell

![Spikes counted in three sweeps against the offset. The slope rule stays flat and the voltage rule falls to zero](report/figures/a19-cell.svg)

In the three sweeps shown, the events accepted by the slope rule peaked well above the gate. It shows that the choice of onset rule matters when the zero moves.

## Check the results

Use Python 3.13 from the repository root. Install Node.js 24 for the browser calculation tests. Create a separate environment for the [pinned packages](requirements.txt). The interactive experiment runs without Python.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python report/quoted.py --check
python -m unittest -q
```

<details>
<summary>Windows Command Prompt</summary>

```bat
python -m venv .venv
.venv\Scripts\activate.bat
python -m pip install -r requirements.txt
set OPENBLAS_NUM_THREADS=1
set PYTHONUTF8=1
python report/quoted.py --check
python -m unittest -q
```

</details>

On Windows with Python 3.13, the reported values matched the saved results. **73 of 73 tests passed.**

## Reproduce the analysis

Run these commands in a fresh copy to keep the saved outputs intact.

```sh
python report/figures.py           # all charts
```

`python suite.py` reruns the suite and `python suite_check.py` recomputes it with separate code. They write results, so use a copy. The mouse recording (19.8 MB) is not included. Fetching it and recomputing its part is described in the [notes](NOTES.md#run-it).

## Repository guide

| Path | Content |
|---|---|
| [`SUITE.md`](SUITE.md), [`suite/settings.json`](suite/settings.json) | the protocol and the settings |
| [`SUITE_RESULTS.md`](SUITE_RESULTS.md), [`FACTORS.md`](FACTORS.md), [`methods.md`](methods.md) | results in detail |
| `suite/`, `factors/`, `origins/` | saved results and interactive pages |
| `report/` | documents, figures, tables, live experiment |
| [`NOTES.md`](NOTES.md) | the earlier front page |

## Limits

The waveforms were built and are no sample of real artifacts. A planted bump is a true event by construction. Offsets are added to finished traces, so amplifier limits are absent. Nothing here concerns extracellular recordings.

Data: Allen Institute for Brain Science (2021), Patch-seq recordings from mouse visual cortex, DANDI 000020, [doi:10.48324/dandi.000020/0.210913.1639](https://doi.org/10.48324/dandi.000020/0.210913.1639), CC BY 4.0.
