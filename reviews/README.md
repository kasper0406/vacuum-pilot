# External review record

Four Claude CLI reviews were run in noninteractive safe mode with tools, slash commands, persistent sessions and configured MCP servers disabled. The Markdown outputs linked below are the original model responses. They assess selected material available at each stage. None independently ran the pipeline, verified the whole paper or inspected the raw strain. These are automated reviews.

| Review | Main issues raised | Actions taken |
|---|---|---|
| [Initial design](design.md) from [proposal](protocol.txt) | Three merger templates were inadequate, and correlated noise could overstate precision. | Used 30 shapes per family, separate binary generation and fitting approximants, nonadjacent dates, per-SNR candidate calibration, instrumental line cuts and paired block resampling. The bank still has limited coverage. |
| [Detector implementation](detector-review.md) | The draft periodogram window stride advanced by samples. Event centering was imprecise. | Corrected the step to two seconds, centered event windows to a sample, added an explicit empty-output error, reran calibration, and checked time recovery, PSD masking and lack of high-to-low leakage. The bad stride raised an indexing error. No reported result uses it. |
| [Spherical solver](radial-review.md) against [equation summary](sphere.txt) | The draft started a secondary transport factor too late. Root and endpoint checks were incomplete. | Transported the log multiplier from c, removed a premature stress cutoff, checked both roots and the no-secondary solution, used a scaled constraint, refined the cut and both energy meshes, and tested the small-width limit. Secondary backreaction before the cut remains an approximation. |
| [First evaluation](results-review.md) | Distinguish rate target from achieved rates, label true-SNR tests, retain real-binary failures, and record input and output hashes. | Reported both rates and denominators, explicit SNR dependence, paired differences and failures. Archived [the code and scores before the extra test](pre-confirm.sha256). Added a secondary full-band rule and checked it on new GPS periods. |

The initial review also proposed a larger population, calibration perturbations, a denser bank and further negative controls. These remain outside this run. Neither a search sensitivity in astrophysical volume nor a population-level false-positive probability can be inferred from these trials.

Automatic approval review blocked a fifth request that would have sent the new optics scripts and outputs to the external service. That material was checked locally using the Rosen integral, the Jacobi equations, numerical refinement and flat-space and constraint tests. The secondary analysis and additional GPS results were also checked locally.

The archived checksum list records the first results and confirmation code before evaluating the new files. It is a local record, without an external timestamp or independent registration. The downloader was updated to check GWOSC sizes for the partially live confirmation files. The selection, cutoffs and scoring code were unchanged.
