# Repository working practices

These instructions carry forward the owner's playbook at
`~/Desktop/agent_playbooks/cbct_analysis.md`.

- Treat `li_fbp/` as the golden reference: its curved and linear detector
  forward/backprojection scripts were used for the conference abstract.
  Preserve this directory unless the owner explicitly authorizes a change.
- Preserve all C++ and CUDA kernels, now under `kernels/`, and the original
  research inputs and results.
- Do not change geometry, detector, attenuation, sampling, or DICOM-derived
  parameter values as part of cleanup or refactoring.
- Read and review the complete intended change before editing. Implement one
  file change at a time and commit that file before changing the next file.
  Treat a file relocation as one change and commit both paths together.
- Before committing, run the affected code and verify its outputs visually or
  mathematically. Save new figures in a subdirectory of `images/`. For moves
  and deletions, also verify retained code/data and moved files byte-for-byte.
  If the hardware or inputs prevent a reconstruction run, state the limitation;
  do not claim numerical reconstruction validation from static checks.
- Keep local healthy-patient/lesion data and new reconstruction figures out of
  Git. Before generating new figures, ensure their destination paths are covered
  by `.gitignore`; add rules for any new directory or image format not already
  covered. Verify coverage with `git check-ignore` and do not force-add ignored
  outputs. Continue saving and validating figures locally, and commit reproduction
  code and reports separately. Existing tracked results remain tracked unless
  the owner requests that they be untracked; ignore rules alone do not untrack them.
- The research goal is forward projection of healthy and lesion images, followed
  by image-domain or projection-domain lesion insertion for muscle metastases.
  The owner identified the marked bilateral body-wall muscle strips in
  `images/original_case_a/original_case_a_del_slice071.png` as intended targets;
  preserve that annotated image. Earlier Case B insertion placement was
  illustrative and is not an approved muscle location. Await the owner's
  location instructions before changing or adding insertions in either case.
  The reference scripts have not yet been integrated with the retained
  lesion/visualization helpers.
- Removed experiments remain available in Git history; see `docs/cleanup.md`.
