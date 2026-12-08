# Guidelines for AI Usage in the CGAL Project

These guidelines apply whenever AI tools are used to prepare a contribution to
CGAL, including code, tests, documentation, and analysis.

## Human Responsibility and Oversight

- AI tools may assist development, but the human contributor is responsible for
  every submitted change. The contributor MUST understand the change, review it
  for correctness and suitability, and be able to explain it.
- AI agents MUST NOT independently produce or submit contributions. An agent may
  draft code or documentation only when monitored by a human developer who is a
  member of the CGAL GitHub organization. The human MUST review and accept the
  final content.
- AI tools MUST NEVER be listed as authors or co-authors. The human contributor
  is the sole author of the contribution.
- Extensive AI-assisted code generation is reserved for contributors with
  sufficient experience in the relevant code and CGAL conventions to review the
  result effectively.
- Contributors MUST NOT use AI to produce changes in areas they cannot
  adequately assess.

## Quality and Testing

- ALL contributions, including AI-assisted contributions, MUST follow the
  relevant code, naming, formatting, and commit conventions.
- Generated changes MUST NOT be submitted without being understood and reviewed.
  AI MUST use an appropriate amount of code comments; lengthy LLM-oriented
  explanations are forbidden. Remove unnecessary or inappropriate comments and
  other generated material.
- Run the relevant tests and checks BEFORE submission. If a check cannot be run,
  identify it and explain why.
- The human contributor MUST ensure that the change is correctly scoped and does
  not introduce unrelated modifications.

## Licensing and Legal Requirements

- Contributions MUST comply with the license applicable to the package and
  files being changed.
- Contributors MUST review AI-generated content for licensing concerns and
  verify the provenance of any code or text that appears to reproduce or closely
  follow an external source. AI output is not evidence that content is original
  or license-compatible.

## Messages and Attribution

- Commit messages, issue text, and pull request messages MUST be written and
  submitted by a human. AI tools MUST NOT write or submit them on a contributor’s
  behalf.
- The only exception is a report of benchmark or test results, which an AI tool
  MAY write for inclusion in an issue or in a pull request message. Such a
  report MUST be limited to the results, the conditions in which they were
  obtained (hardware, compiler, options, input data), and the conclusions drawn
  from them. The human contributor MUST check it against the actual results,
  mark it clearly as AI-generated, and submit it themselves.
- AI assistance MUST be disclosed in the commit message using this trailer:

  ```text
  Assisted-by: AGENT_NAME:MODEL_VERSION [TOOL1] [TOOL2]
  ```

- Use the AI tool or framework name for `AGENT_NAME` and the specific model
  identifier for `MODEL_VERSION`. Do NOT guess a model version. List any
  specialized analysis tools used (e.g., coccinelle, sparse, smatch, clang-tidy).
  The square brackets around `[TOOL1] [TOOL2]` in the format indicate that this
  part is optional; do not include the brackets in the trailer. Basic
  development tools such as git, gcc, make, and editors should not be listed.
- The human contributor MUST add an accurate trailer.

Example:

```text
Assisted-by: Claude:claude-opus-4.6
```

```text
Assisted-by: Claude:claude-3-opus coccinelle sparse
```

If you are unsure whether a use of AI complies with these guidelines, ask the
project maintainers BEFORE submitting the contribution.
