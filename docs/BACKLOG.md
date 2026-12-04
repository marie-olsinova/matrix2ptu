# Backlog

Planned work that is agreed but not scheduled. See `REPORT.md` §9 for open questions.

## Done

### A. Reduce memory use: smaller and fewer arrays  *(done 2026-10-16)*

**Problem.** Peak memory was about 12× the `.raw` size. Most of it was not photons:
sync records are 91 % (Matrix) and 77 % (Sequence) of all words, and several
full-length 8-byte arrays were kept at the same time.

**What was changed:**
* `rawstream.decode` works in blocks of 8 M words. The unwrapped clock is no longer
  built for every word, and there are no full-length index arrays. Output arrays are
  allocated once, after counting the record types. The per-photon word index
  (`ph_word`) was dropped; nothing used it.
* The TDC calibration is built from one joint (element × code) histogram instead of
  per-element copies.
* The pulse train is built in place in the memory of the sync time array, instead of
  5–6 full-length float64 arrays. The smoothing runs block-wise with the same
  arithmetic. The array is freed once photons and markers are located.
* Photon timing (fine time, delays, pulse, micro time) is computed in blocks of 4 M
  photons. The absolute time and phase are kept only when validating
  (`keep_validation_data`).
* Photons are sorted by pulse once, with a stable sort. Each output file then only
  inserts the few markers, instead of a full `lexsort` of all records per file. Records
  are encoded and written block-wise (`ptu_writer.write_ptu_t3`).
* The line-pass index is int32. It was not worth changing the word indices to int32,
  because they are no longer full-length.

**Result** (`/usr/bin/time -v`, peak resident memory, conversion without `--validate`):

| file | before | after |
|---|---|---|
| Matrix.raw (90 MB) | 1.21 GB, 2.2 s | 0.60 GB, 1.9 s |
| Sequence.raw (600 MB) | 7.19 GB, 27.8 s | 2.89 GB, 25.4 s |

**Acceptance — met:**
* PTU files byte-identical to the previous output, apart from `File_GUID` and
  `File_CreatingTime`. Checked for Matrix (both modes), Sequence (both modes,
  combined and split per sequence), the TDC tables and the conversion reports.
* All validation checks pass: Matrix 23/23, Sequence 25/25.
* Unit tests pass.

### B. Keep the sync records out of memory  *(done 2026-10-16)*

**Planned:** a compact sync model, i.e. one linear fit per block of about 64 sync
records instead of one smoothed time per record.

**Done instead (same goal, exact):** a linear fit per block would have changed the
micro times slightly. But the smoothing is local, so the existing smoothed sync times
can be **recomputed on demand** from the `.raw` file, block by block, with the same
arithmetic. The output stays bit-identical, and no per-record sync array is ever held
in memory.
* `rawstream.decode(..., keep_sync=False)` reads the file in blocks of 2 M words and
  never holds the whole `.raw`. It stores the unwrap state per block and the sync code
  histogram. `SyncReader` re-reads sync records for any range on demand.
* `timing.StreamedPulseTrain` (built by `streamed_pulse_train`) does three things:
  * one scan pass for the interval check, the missing records and the jitter;
  * the smoothed time at each block start, from values captured during that scan;
  * full 4 M-record blocks computed when photons need them (3 blocks cached).
  The moving mean is computed in sub-chunks with the running sum carried over, so
  the additions happen in the same order as one `np.cumsum`. Results are
  bit-identical to the in-memory `pulse_train_from_times`, which is still used for
  tiny files, by the tests and by `tools/make_figures.py`.
* Scan markers are located in the same sweep as the photons, so each pulse-train block
  is computed about once. Without this the run took 64 s instead of 31 s.
* The TDC calibration for the sync channel comes from the histogram. The sync-code
  histogram had been the 2.9 GB peak after A: a full-length int64 temporary.
* Smaller processing blocks: 2 M words, 1 M photons. Results do not depend on them;
  tests force tiny blocks.

**Result** (peak resident memory, conversion without `--validate`):

| file | before A | after A | after B |
|---|---|---|---|
| Matrix.raw (90 MB) | 1.21 GB, 2.2 s | 0.60 GB, 1.9 s | **0.44 GB**, 2.9 s |
| Sequence.raw (600 MB) | 7.19 GB, 27.8 s | 2.89 GB, 25.4 s | **1.49 GB**, 31.2 s |

The remaining peak is mostly per-photon data: the decoded photon records (11 bytes per
photon) plus the outputs (11 bytes per photon) during the photon sweep. On top of that
come a few hundred MB of pulse-train blocks and temporaries.

**Acceptance — met:** the PTU records, TDC tables, conversion reports and figures are
byte-identical to the previous version. Checked for Matrix and Sequence, both modes,
combined and split per sequence. Validation: 23/23 and 25/25. Unit tests: 12/12,
including streamed vs in-memory pulse train with gaps and tiny blocks, and chunked
vs one-shot smoothing.

### D. Memory of `--validate`  *(done 2026-10-16)*

**Problem.** With validation, Sequence.raw peaked at 7.3 GB, against 1.5 GB for the
conversion alone. Three things were held at full size: the whole PTU decoded by
ptufile, full-length temporaries in the image reconstructions, and full `lexsort`s
for the round-trip check.

**What was changed** (`validate.py`):
* `iter_ptu_records` decodes each PTU with ptufile in blocks of 2 M records, adding
  the overflow carry. Every block ends on a photon or marker record (trailing overflow
  records start the next block), so the carry is exact. A block that holds only
  overflow records grows until it reaches an event.
* Two passes per file:
  1. structure, counts, round trip and timing (S1–S4); markers are collected here;
  2. images and histograms (I1, D1, D2): the histograms are accumulated, and the
     D2 per-element shifts come from one (channel × dtime) histogram.
* **S3 now compares in file order** instead of sorting both sides. The writer
  keeps the converter's order, so this check is stricter than before. If it fails,
  the old order-independent comparison runs to say whether only the order differs.
* The S4 RMS is combined block-wise (Chan et al.); the printed values are unchanged.
* `image_from_raw` works in blocks of photons.

**Result** (peak resident memory and run time, conversion + `--validate`):

| file | before | after |
|---|---|---|
| Matrix.raw | 1.24 GB, 6.5 s | 1.16 GB, 5.4 s |
| Sequence.raw | 7.31 GB, 75 s | **2.67 GB**, 52 s |

The remaining peak is the conversion with the validation data kept: 16 bytes per
photon for the absolute time and phase. For Matrix it is tttrkit's reconstruction.

**Acceptance — met:**
* `validation_report.json` and `raw_image.npy` are identical to the previous version
  for both datasets (all check texts, notes and per-element offsets).
* The PTU outputs are unchanged.
* Validating the split per-sequence files passes (16 checks).
* Unit tests: 13/13. New test: block-wise decoding == full decode, with blocks
  of 5–17 records and gaps of more than 1023 wraps.

## Open

### Discussed, not scheduled

* **C. Fully streaming conversion:** constant memory regardless of file size. After B,
  the `.raw` and the sync records are already streamed. What remains is per photon:
  * read photons from the file during the sweep instead of decoding them up front
    (saves 11 bytes per photon);
  * write the PTU without the global pulse sort, using a bounded reorder buffer.
  Only needed for acquisitions with many hundreds of millions of photons.

### Proposed 2026-10-21 (from the `.obf` work; not agreed yet)

* **E. Optional removal of flyback photons.** In the 561 nm STED dataset 14 % of the
  photons arrive during the scanner flyback, apparently with STED blanked (confocal-like
  decay; OBF_REPORT §6.3). Image readers ignore them. Software that histograms a whole
  file would not. *Done 2026-11-30:* `output.drop_outside_line_windows` (default `false`
  keeps all events). The photons are removed after the pixel assignment, before writing;
  the count per sequence is always in the conversion report, the choice in the PTU header
  (`UsrMX_OutsideLineWindows`). *Default `true` since 2026-12-04* (`--keep-all-photons` keeps
  them); checked on Matrix, Sequence, the 561 nm STED data (13.7 % removed), the two-detector
  and the FCS data, all validation checks pass.
* **K. Batch conversion:** *done 2026-11-30:* `matrix2ptu batch FOLDER`, shared YAML
  settings, `.raw` paired with the `.msr` of the same name, summary CSV/JSON.
* **L. Point measurements (FCS):** *done 2026-12-03:* `scan.measurement: point` (automatic
  for Imspector scan mode `t`). PTU without image tags, series window from the line marker
  and 1/line frequency, validation against Imspector's time-series stack (T1, D1, D2).
  Tested on `M1_FCS_10s_beads` (17/17 checks). Open: free dye in solution (B2), buffer
  only (B4), the second Matrix, and the 9.8 ppm difference between Imspector's time-series
  bins and the laser clock (only matters for comparing with Imspector's trace).
* **M. Two detectors in one acquisition:** *done 2026-12-04:* one event file per detector with
  identical parameters; detector from `input.detector` or the file name; shared `.msr`
  paired by parameters; validation per detector. Tested on `M1_/M2_beads_sequence_LA1_LA1_A4`
  and `..._LA5_LA2_A4` (accumulation 5 for M1 / 561 nm, 2 for M2 / 488 nm, 20 us per pass;
  21/21 checks per detector). The M1 stream there has 11.5 % of its photons during the
  flyback; `drop_outside_line_windows` removes exactly those and leaves the images unchanged.
* **F. Pixel reassignment:** *done 2026-10-22 with a bead calibration* (ISM_REPORT.md):
  `ism-calibrate` / `ism-reassign`, event-level reassigned PTUs.

### Proposed 2026-10-22 (from the reassignment work; not agreed yet)

* **G. Calibration at the target's scan position.** Beads (12 µm off-centre) and Dense
  (centred) gave different confocal shift scales (1.0 vs 1.4). A bead series at scan
  offsets 0 / ±10 µm would show whether the scan position matters.
* **H. Detector crosstalk.** About 1.2 % of photons are neighbour-element crosstalk
  (crosstalk filter off). Measure per element pair and/or acquire with the filter on.
* **I. Frequency-dependent reassignment / multi-image deconvolution.** STED shifts depend
  on spatial frequency (core vs halo), and so, probably, do the confocal shifts at fine
  scales. A Fourier-reweighted method could use this; simple pixel reassignment cannot.
* **J. Gated STED reassignment.** Shifts per micro-time window (the STED PSF narrows with
  time after the pulse).
