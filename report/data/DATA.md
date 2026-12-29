# Values behind the figures

Each file holds the values drawn in the figure with the same number, and in the article figure whose name starts with an a and the same number. Times are in ms, voltages in mV, slopes in mV/ms. All traces are simulated except in files 18, 19 and 20, which come from one recorded mouse cell (Allen Institute for Brain Science, DANDI 000020, CC BY 4.0). A fate of found means a planted event that was accepted, missed one that was not, false an accepted event on no planted time.

| File | One row is | Columns and source |
|---|---|---|
| `03-scene.csv` | a sample of a trace, or a planted event | offset, smoothed voltage, fate under the slope rule with the gate. Every fourth sample. From [spikes.py](../../spikes.py) |
| `05-slope.csv` | a sample near the weak peak | voltage and slope as built and with 15 mV added |
| `07-counts.csv` | one offset, every 0.5 mV | counts for both onset rules with and without the gate. **Made for this report**, checked against [the saved counts](../../origins/simulated.json) every 5 mV |
| `08-height.csv` | one event height and rule | slope spikes added by 15 mV, mean and 95% interval over 200 traces, from the [factorial](../../factors/summary.json) |
| `10-suite.csv` | one condition and offset or gain | planted events found and inserted shapes counted, with and without the gate, from the [suite counts](../../suite/table.json) |
| `11-margins.csv` | one event or shape of one seed | highest point of the smoothed shape after the offset. **Made for this report** from the [settings](../../suite/settings.json) |
| `13-c6.csv` | a sample or a planted event or counted shape | the first seed of C6 at two offsets |
| `14-gates.csv` | one condition and gate | found and artifacts, from the sensitivity grid of the suite |
| `15-gain.csv` | one gain and rule | slope events lost, added and replaced against unit gain, from the suite counts |
| `17-plateau.csv` | a sample of the plateau control | smoothed voltage, the peak and the two bases of its prominence |
| `18-recorded.csv` | a 2 ms bin, or a counted spike | lowest and highest raw voltage in the bin, or the peak of the spike, from [the saved view](../../origins/view.json) |
| `19-cell.csv` | one offset | spikes counted in three sweeps by each rule, from [the saved measurements](../../origins/measured.json) |
| `20-lag.csv` | one offset | pairs with both onsets, median, least and most difference, spikes where the voltage rule is first |
