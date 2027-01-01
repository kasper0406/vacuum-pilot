**Main risk:** the veto and glitch cuts can manufacture apparent gains. Freeze banks, thresholds, PSD rules, tile clustering and veto order on the calibration dates, then hash them before opening the new dates.

**Recovery**
- Inject identical signals (times, sky, polarization, SNR) into both pipelines, and compare them at equal *achieved* FAR. Report discordant pairs, with intervals from a date-block bootstrap.
- Match effective trials: a larger bank raises the noise maximum.
- Report log and generalized chirps separately, by SNR and bank mismatch, including off-bank parameters.
- Count vetoed injections as misses. Binary-like chirps are the likely casualties, so publish the veto confusion matrix.
- Minimum-site ranking penalizes unequal antenna response. Don't inject only balanced signals.

**Glitches**
- Report enriched dates separately, never pooled into FAR without reweighting. External labels may miss your glitch classes.
- Chi-square grows with SNR under template mismatch, so test loud off-bank chirps.

**FAR**
- Apply the entire pipeline, vetoes included, to every slide. Slides must exceed light travel time plus signal and glitch correlation lengths.
- Slides reuse data, so they aren't independent. Use (n+1)/(N+1), and state the live-time floor.
- Slides miss correlated noise.

**Failure tests**
1. Zero-amplitude injections: recovery must equal the false-alarm probability.
2. Held-out slides: counts must be consistent with the calibrated FAR, per date.
3. Single-site glitch plus weak coincident noise: must not trigger.
4. Balanced coincident glitches: expect failure, and quantify it.
5. Tile-boundary and PSD-contaminated injections: bound the loss.
6. Ablate each veto: drop any without held-out benefit at fixed FAR.
