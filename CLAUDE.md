# groupstats repository guidance

## Shared conventions

- Work on `main`. Create a new branch only when the user explicitly asks for one.
- Commit and push only when the user asks. Push to `main`.
- Commit only changes needed for the current request. Before pushing, review all commits that would be sent to the remote. If any are unrelated to the request, ask the user before pushing.
- Push only R scripts (`.R`), R Markdown source files (`.Rmd`), and Markdown files (`.md`) to GitHub. Before pushing, check every changed path in every outgoing commit, including deletions and renames. Stop if any path has another extension, except the package files listed under Package workflow.
- Keep small tasks inline. When writing new code, add a helper only if it has a clear benefit, such as making complex logic easier to read or sharing logic across callers.
- No fallback code. Fail fast to prevent hiding broken functionality.
- Whenever you write or edit code, add or update the relevant documentation in the same change.
- Use `data.table` for data wrangling in code written to handle flow cytometry or sequencing data, regardless of dataset size. Also use `data.table` for wrangling other datasets expected to be large. Prefer `dplyr` and `tidyr` for other data wrangling and `ggplot2` for visualizations. Use other packages when the specified packages cannot meet the task's requirements.
- Never inspect, print, or commit sensitive/identifiable data or credentials.
- Never overwrite raw inputs or manually curated files. Raw inputs are externally supplied source files. A script or workflow step may regenerate its own derived outputs at their configured paths. Any other step that reads those outputs must treat them as read-only.
- Agent-run checks that need data must use synthetic fixtures and separate test output paths. Keep real-data runs in the approved environment and keep their logs, warnings, and errors out of agent tools and chat.

## Code and readability

- Reuse existing helpers when they fit the behavior you need. Match the surrounding R style and use names that describe what the code does.
- Preserve existing function arguments, defaults, and return values unless the task calls for a change. When editing statistical functions, check how the results are used by the plotting functions and preserve the documented meaning of raw and adjusted p-values.

## Package workflow

- Package code lives in `R/`, and testthat tests live in `tests/testthat/`. The package supports R 4.1.0 and later.
- Package files may also be pushed: `DESCRIPTION`, `NAMESPACE`, `LICENSE`, `.Rbuildignore`, `.gitignore`, `groupstats.Rproj`, and help files in `man/` (`.Rd`).
- Update roxygen comments when exported behavior changes. Run `devtools::document()` to regenerate affected help files in `man/` and `NAMESPACE`.
- Run `devtools::test()` for code changes. Run `devtools::check()` when changes affect package-wide behavior, metadata, or documentation.
