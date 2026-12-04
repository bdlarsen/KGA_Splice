# KGA Splice Pipeline: agent guidelines

- Communicate with the user in Danish; keep commands, identifiers and technical terms unambiguous.
- Write and maintain documentation and source-code comments in English. Preserve the language of user-facing messages and reports unless a task explicitly requests changing it.
- KGA Splice Pipeline is a research and validation candidate, not an approved clinical diagnostic tool. Distinguish observations, predictions and unvalidated hypotheses; do not make clinical conclusions.
- Read [README.md](README.md) and relevant documentation for the specific task. Inspect current code and configuration before claiming what is implemented, enabled or tested.
- Protect patient and reference data: use read-only inputs, create unique output locations, and never overwrite or delete existing data. The user decides what can be removed or stopped; do not stop active work without explicit approval.
- The agent may write only inside the pipeline project directory. Treat original data and all paths outside it as read-only, including output and scratch locations; ask the user to perform any required external writes separately.
- Do not include patient identifiers, variants, local data, credentials or sensitive paths in shared customization files, commits, external services or tool requests. Use synthetic fixtures and placeholders.
- Preserve treatment distinctions: nt and puro from the same patient are not independent biological replicates. Do not present descriptive results as validated differential statistics.
- Use established tools and documented methods where suitable. Verify assumptions, coordinate systems, strand, evidence thresholds, tool versions and failure behavior; document limitations.
- Save Linux shell scripts with LF line endings, including when editing on Windows; after creating or modifying a script, verify that it contains no CRLF line endings and check its shell syntax before delivery.
- Test the actual changed behavior with focused existing tests, then report what passed and what remains untested. Do not claim real Docker, IGV or patient validation from mocks.
- Preserve unrelated changes. Update directly related documentation. Prefer explicit failures and informative logs over silent fallbacks.
