# Defining a spike

## Fixed rules

The analysis uses intracellular voltage in mV and milliseconds, so 1 mV/ms equals 1 V/s. Smooth with a symmetric Gaussian of 0.06 ms standard deviation, then differentiate using centered differences. This is offline processing. Confirm local maxima of the smoothed trace reaching −40 mV with at least 12 mV prominence. Flag a possible plateau if the raw maximum within ±0.4 ms repeats at least three times. This warning alone cannot diagnose clipping.

Analyze the stimulus from 3 ms after its onset up to, but excluding, its end. For each confirmed peak search back at most 3 ms, stopping at the previous candidate or analysis boundary. Interpolate the first upward crossing of −15 mV or 30 mV/ms separately. Between adjacent samples use the fraction (threshold − first value)/(second − first). A linear ramp therefore gives exact crossing time up to roundoff. For each rule require 1.5 ms between accepted peaks. Markers in the raw voltage panel show the smoothed crossing level. Interspike intervals use successive accepted onsets. Compare peak identities one to one in chronological order within ±0.5 ms. Missing and extra peaks are relative to a supplied reference.

## Planted peaks

Sweep 1 is for development. Sweeps 2–4 use independent Gaussian voltage noise (0.27 mV SD, NumPy seed equal to sweep ID), the same nine planted Gaussian peaks with a sweep-dependent shift, and a 100 mV discontinuity at the start of a 10–110 ms synthetic epoch. Use 40 kHz sampling. These are repeated challenges on one synthetic template. The frozen default rules each miss three of nine events on every evaluation sweep, with no extras. The 1.1 ms pair defeats both refractory rules and a weak event fails peak confirmation. The slope rule misses the broad event and the voltage rule misses the low-amplitude event. On sweep 2, the first voltage interval is 28.84 ms versus 15.06 ms for slope.

Polyphase FIR decimation to 20 and 10 kHz before smoothing preserves the default counts. On sweep 2 the first shared event's onset difference moves from 0.419 to 0.436 ms at 10 kHz. A 0.35 ms smoothing width at 40 kHz reduces voltage counts to two per sweep while slope counts remain six. Resolution and threshold alternatives are sensitivity checks. No cross-cell generalization is inferred.

## Measurements and reuse

Allen Institute for Brain Science (2021), [Patch-seq recordings from mouse visual cortex](https://doi.org/10.48324/dandi.000020/0.210913.1639), version 0.210913.1639, DANDI archive. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [IPFX data guide](https://ipfx.readthedocs.io/en/latest/download_data.html) identifies the mouse archive. The derived measurements in measured.json and the table transform these recordings by scaling, filtering and extracting features. The original file is excluded. Source asset ID and SHA-256 are in measured.json.

The selected NWB 2.2.5 session 1003321768 for mouse sub-1001658958 contains three X4PS_SupraThresh sweeps numbered 20–22. Use all three with the frozen rules. Require matching sweep numbers, response CurrentClampSeries in volts and stimulus CurrentClampStimulusSeries in amperes. Check matching sample times to 1 ns and a uniform clock in seconds. Apply conversion and offset once in SI before converting to mV and pA. For example, 170 raw stimulus units × 10⁻¹² A × 10¹² pA/A gives 170 pA to float32 precision. Both clocks are 50 kHz. Compare each sweep separately with time relative to its own start. Current transitions at indices 30000 and 80000 define [600,1600) ms, excluding the earlier test pulse. Do not concatenate the absolute sweep clocks. On sweep 20 the first accepted peak at 620.58 ms has voltage onset 620.376 ms and slope onset 620.221 ms at −32.80 mV. Counts and median time differences describe the recorded sweeps. Treating every spike as an independent cell would understate uncertainty.

For a separate trusted local NWB file use `python local_data.py nwb local/manifest.json`. The JSON object requires file (relative filename), citation, version, terms, specimen, sha256 and sweeps. Each sweep has id, response and stimulus HDF5 paths and epoch_ms as two absolute NWB times in ms. The command expects step stimuli and reports candidates and accepted onsets. Inspect clocks and epochs before interpretation.

## Blinded manual check

Provide only the [blank sheet](blind/sheet.csv) and three trace CSVs from blind/ to an independent reader. Ask for one peak time in ms per row in [13,110), repeating the sweep number. Save the completed copy separately at local/labels.csv. Run `python local_data.py labels local/labels.csv` to print matched pairs (annotation first), unmatched manual peaks and extra detections. Incomplete sweeps are rejected. No genuine annotations have been collected.

## Choosing candidates and finding onsets are two steps

`origins.py` splits the detector. `candidates` returns sample numbers. `onsets` takes them as given and never looks for peaks. With rule A the two together reproduce the original `extract` exactly.

| Candidate rule | Condition |
|---|---|
| A, original | local maximum of the smoothed trace, at least −40 mV, prominence at least 12 mV |
| B | local maximum, prominence at least 12 mV inside ±5 ms, no height condition |
| frozen | the list and search windows of rule A at zero offset |

Prominence is the drop from the peak to the higher of the two lowest points on either side, before the trace rises above the peak. A constant cancels in it. The refractory time (1.5 ms, earlier spike wins) acts in the onset step for both rules. Every local maximum with at least 3 mV prominence ends in one class per threshold rule: below −40 mV, small prominence, threshold not reached, refractory or accepted. For the frozen list there is one more, not in the list.

**Sweep 2 at 0 and +15 mV.** Under rule A the candidates go from eight to nine. The slope rule gains the weak event at 99.2 ms, which was below −40 mV. The voltage rule gains the small fast event at 38.2 ms, which was a candidate all along but did not reach −15 mV. With rule B or the frozen list the slope rule gains nothing and the voltage rule still gains 38.2 ms. Rule B counts seven slope events at every offset, frozen six. An offset of 5 mV is enough for the slope change under rule A.

**200 new traces, 9 planted events each.** Mean accepted events per trace:

| Offset (mV) | Slope, A | Slope, B | Slope, frozen | Voltage, A | Voltage, B |
|---:|---:|---:|---:|---:|---:|
| −30 | 5.09 | 7.11 | 6.12 | 2.65 | 2.65 |
| −15 | 5.72 | 7.11 | 6.12 | 5.31 | 5.31 |
| 0 | 6.12 | 7.11 | 6.12 | 6.04 | 6.04 |
| +15 | 7.11 | 7.11 | 6.12 | 6.92 | 6.92 |
| +30 | 7.11 | 7.11 | 6.12 | 7.20 | 7.20 |

Over 2400 pairs of trace and nonzero offset, the set of slope events changed in 1748 under rule A and in none under B or the frozen list. The derivative changed by at most 1.7 × 10⁻¹² mV/ms, edges included, and slope onsets by at most 4.3 × 10⁻¹⁴ ms. This is rounding.

At zero offset rule A misses 2.88 planted events per trace with the slope rule: 0.99 at the candidate gate, 0.90 at the threshold and 1.00 to the refractory time (rounded separately). Rule B misses 1.90, with no loss at the candidate step.

**Stress cases, slope rule, accepted events per trace (planted events found).** Extra detections were zero except with glitches.

| Case | A | B |
|---|---:|---:|
| drift −0.2 / +0.2 mV/ms for 100 ms | 6.09 / 7.11 | 7.09 / 7.11 |
| slope threshold 20 / 40 mV/ms | 6.94 / 6.01 | 7.93 / 6.99 |
| broadened by 0.15 / 0.3 ms | 6.09 / 6.04 | 7.08 / 6.08 |
| sampling 20 / 10 kHz | 6.11 / 6.08 | 7.09 / 7.08 |
| three 20 mV glitches of 0.15 ms at rest | 6.12 | 10.11 (7.11 found, 3 extra) |
| the same glitches at +15 mV offset | 10.11 (7.11 found, 3 extra) | 10.11 (7.11 found, 3 extra) |
| gain 0.9 / 1.1 | 6.44 / 6.31 | 7.02 / 7.31 |

Broadening affects the voltage rule more. At 0.3 ms it finds 2.92 events instead of 6.04, because peaks fall below −15 mV. The median onset difference grows from 0.36 to 0.64 ms, but over fewer events, since only those accepted by both rules count. Peak times of accepted slope events stay within 0.12 ms of the planted times in all cases. An onset has no planted true time, so onset differences are disagreement, not error.

**The planted weak event sets the size of the effect.** The slope events that 15 mV adds per trace under rule A, by mean height of that event:

| Height (mV) | 10 | 15 | 21 | 27 | 35 |
|---|---:|---:|---:|---:|---:|
| Added | 0.01 | 0.95 | 0.99 | 0.35 | 0 |

A lower one stays under the gate, a higher one passes it without help. Rule B adds none at any height.

**The measured cell.** The file belongs to the published, fixed version 0.210913.1639 of DANDI 000020. [source.json](source.json) records asset, blob, size, checksum and sweeps. Sweeps 20–22 are the original ones. Sweeps 18 and 32–34 are held out but come from the same cell. In sweeps 12–16 the voltage stays below −35 mV during the step. There rule A admits one candidate at 0 mV and five at +15 mV, rule B none, and no rule accepts a spike. A and B accept the same 105 and 24 slope events. A drift of +0.2 mV/ms, which adds up to 20 mV, costs the voltage rule 30 of the 105 events. Further sessions of the same animal exist in the same archive under the same license. They were not analyzed.

**Checks.** A second implementation with direct convolution, an explicit walk for the prominence and a linear search for the crossing gives the same candidates, and onsets within 10⁻⁶ ms, on six traces at two offsets under both rules. A triangle of 40 mV/ms gives the analytic crossing times to nine decimals.

The height gate and the prominence window are separated in [FACTORS.md](FACTORS.md).
