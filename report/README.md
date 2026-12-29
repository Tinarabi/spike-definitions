# Report

| Document | For whom | Formats |
|---|---|---|
| Summary | one page for a busy reader | [Markdown](summary.md), [PDF](summary.pdf) |
| Article | readers from any field | [Markdown](../article.md), [web page](article.html), [PDF](article.pdf) |
| Technical report | readers who want every step | [Markdown](report.md), [web page](report.html), [PDF](report.pdf) |
| Slides | a ten-minute talk | [PDF](slides.pdf), [source](slides.md) |
| Live experiment | anyone with a browser | [one file](experiment.html), works offline |

## Figures

| Figure | What it shows | Values |
|---|---|---|
| [01](figures/01-story.svg) | the whole story, drawing | [editable](figures/01-story.excalidraw) |
| [02](figures/02-idea.svg) | the wave and the gate, drawing | [editable](figures/02-idea.excalidraw) |
| [03](figures/03-scene.svg) | one trace counted twice | [CSV](data/03-scene.csv) |
| [04](figures/04-detector.svg) | the detector in four steps, drawing | [editable](figures/04-detector.excalidraw) |
| [05](figures/05-slope.svg) | the peak moves, the slope does not | [CSV](data/05-slope.csv) |
| [06](figures/06-shift.svg) | what a constant moves, drawing | [editable](figures/06-shift.excalidraw) |
| [07](figures/07-counts.svg) | count against offset | [CSV](data/07-counts.csv) |
| [08](figures/08-height.svg) | height of the weak event | [CSV](data/08-height.csv) |
| [09](figures/09-test.svg) | how the suite works, drawing | [editable](figures/09-test.excalidraw) |
| [10](figures/10-suite.svg) | main result, every row | [CSV](data/10-suite.csv) |
| [11](figures/11-margins.svg) | which side of the gate | [CSV](data/11-margins.csv) |
| [12](figures/12-guard.svg) | the gate helps and harms, drawing | [editable](figures/12-guard.excalidraw) |
| [13](figures/13-c6.svg) | one trace of C6 | [CSV](data/13-c6.csv) |
| [14](figures/14-gates.svg) | other gate values | [CSV](data/14-gates.csv) |
| [15](figures/15-gain.svg) | a wrong gain | [CSV](data/15-gain.csv) |
| [16](figures/16-window.svg) | the plateau control, drawing | [editable](figures/16-window.excalidraw) |
| [17](figures/17-plateau.svg) | the plateau, exact | [CSV](data/17-plateau.csv) |
| [18](figures/18-recorded.svg) | one recorded sweep | [CSV](data/18-recorded.csv) |
| [19](figures/19-cell.svg) | recorded cell under offsets | [CSV](data/19-cell.csv) |
| [20](figures/20-lag.svg) | which rule fires first | [CSV](data/20-lag.csv) |
| [21](figures/21-closing.svg) | the study on one page, drawing | [editable](figures/21-closing.excalidraw) |

The article has its own calm figures: [a03](figures/a03-scene.svg), [a07](figures/a07-counts.svg), [a10](figures/a10-suite.svg), [a11](figures/a11-margins.svg), [a17](figures/a17-plateau.svg) and [a19](figures/a19-cell.svg). Each draws the values of the table with the same number.

Every figure is also saved as PNG. [DATA.md](data/DATA.md) explains the tables, and [numbers.json](numbers.json) lists every quoted number with its source.

## Saved results of the study

| Table | Content |
|---|---|
| [Suite settings](../suite/settings.json) | conditions, offsets and seeds |
| [Suite counts](../suite/table.json) | every row of the suite |
| [Suite events](../suite/events.csv.gz) | every candidate with its state |
| [Factorial](../factors/summary.json) | gate and window by event height |
| [Earlier simulation](../origins/simulated.json) | the 200 traces and the one sweep |
| [Recording](../origins/measured.json) | derived counts for the mouse cell |
