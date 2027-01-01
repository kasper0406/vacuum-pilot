**Verdict:** one blocking bug and no statistical leakage in the code shown. This is from reading only. I ran nothing and did not see `fetch.py` or the threshold and bootstrap code.

## Must fix

**PSD stride in `weights()`.** `sliding_window_view(chunk,4*FS,axis=1)[:,::2]` advances by 2 *samples*, not 2 seconds. That gives 30,721 windows against a 31-element `ok` mask, so `[:,ok]` should raise `IndexError`. Use:

```python
y = np.lib.stride_tricks.sliding_window_view(chunk, 4*FS, axis=1)[:, ::2*FS][:, ok]
```

If you have results already, they came from different code. Rerun calibration after the fix, and check that whitened noise has approximately unit variance.

## Smaller defects

- **Event tile edges:** `start = round(epoch-gps-3.5)` puts the event anywhere from 3.0 to 4.0 s, while only [3,4) is searched. Events near an integer GPS second can peak outside the tile. Injections sit at 3.35–3.65 s, so they never test this. Slice event buffers at sample resolution to centre them. This affects only the descriptive event test.
- **Empty output:** `save()` fails on `rows[0]` if every event in a group is rejected.

## Leakage checks

- PSDs come from the partner 64 s block, with event neighborhoods masked.
- Calibration and test files are disjoint, and no score feeds back into the bank or weights.
- Slides check validity of both buffers and skip the overlapping offset 1.
- Noise, injections and events get the same one-second, 30-template-per-family maximization.
- DQ/injection masks, SNR normalization, lag indexing and the Δ formula look correct.

## Verify downstream

These would invalidate the quoted rates or intervals if mishandled:

- `noise` includes zero-lag rows. Calibrate the search threshold on `shift != 0` only.
- Divide by surviving tile-seconds, summed over slides, not by file duration.
- Resample at least whole 128 s pairs, because paired blocks supply each other's PSD. Keep all slides, SNRs and both injection families together. Slides reuse the same data, so they are not independent exposure.

## Scope limits

- **SNR-specific thresholds:** they use the true injected SNR, which is unknown for real triggers. The 5% figure is a conditional benchmark, not a deployable error rate. Event classifications need a prespecified rule for choosing a threshold.
- **Time resolution:** the 512 Hz grid allows about 1 ms of timing error, or roughly 1.5 rad of relative phase between 60 and 300 Hz. This can degrade the extrapolated Δ for both families. Calibration absorbs the effect on binary misidentification, but log recovery may suffer. Changing it now would alter the frozen plan, so report it or amend the plan before evaluation.
- **Central injections:** recoveries omit tile-boundary losses, so they are optimistic for arbitrary arrival times.
- **SNR definition:** the five-bin PSD maximum filter lowers the weights, so "SNR 8" is relative to this PSD, not a standard optimal SNR.
- **Population:** three files per group, aligned equal spins, no precession or higher modes, and a log family matching the bank's functional form. Results do not generalize beyond that.

Once the stride is fixed and the downstream points confirmed, I see no reason in this code to delay evaluation.
