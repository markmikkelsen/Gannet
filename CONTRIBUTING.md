# Contributing to Gannet

Thank you for your interest in improving Gannet! Bug reports, feature requests, and pull requests are all welcome.

- **Questions and problems:** check the [documentation](https://markmikkelsen.github.io/Gannet-docs) and [FAQ](https://markmikkelsen.github.io/Gannet-docs/faq.html) first, then post on the [Gannet forum](https://forum.mrshub.org/c/mrs-software/gannet/9) on the MRSHub.
- **Bugs and feature requests:** open an [issue](https://github.com/markmikkelsen/Gannet/issues/new/choose) using one of the templates.
- **Pull requests:** open them against the `dev` branch (`main` holds releases). Keep each one focused on a single change, match the surrounding MATLAB style, update the version date of any module you change, and make sure the tests in `tests/` pass. CI runs them on every pull request.

## Use of AI in development

Gannet is developed with the assistance of AI tools, primarily [Claude](https://claude.ai) (Anthropic), as stated in the [README](README.md#use-of-ai-in-development). This section describes how AI-assisted code is reviewed and credited, for both the maintainers and outside contributors.

### Review

- **A human is responsible for every change.** Whoever submits a commit or pull request is accountable for all of its contents, whether they wrote it themselves or an AI tool did.
- **The lead developer inspects all AI-generated code before it is published.** No AI-generated change is merged into `dev` or `main` without that review.
- **AI tools do not commit or push on their own.** An AI tool may draft changes, open a branch, or open a pull request, but nothing is committed, pushed, or merged without explicit human approval.
- **The usual checks still apply.** AI-assisted changes go through the same pull request review, the same CI test suite, and the same style and versioning rules as any other change. Changes to the fitting or quantification code should be checked against the end-to-end reference values in `tests/`.
- **Check what the tool claims.** Verify any references, MRS methods, vendor file-format details, or numerical results an AI tool suggests against primary sources before relying on them.

### Credit

- **Commits:** add a `Co-Authored-By` trailer naming the AI tool and model to any commit with substantial AI-generated content, for example:

  ```
  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
  ```

  A link to the AI session that produced the change (e.g., a `Claude-Session:` trailer) is welcome but optional.
- **Pull requests:** say in the description that AI tools were used, and roughly for what (e.g., drafting code, writing tests, or editing documentation).
- **Small help does not need credit.** Autocomplete-style suggestions, spelling fixes, and similar minor help do not need a trailer.

### Guidance for AI tools

[`CLAUDE.md`](CLAUDE.md) gives AI coding assistants the repository structure, conventions, test commands, and working rules. Keep it up to date when those change.

### Outside contributors

You are welcome to use AI tools when contributing, as long as you follow the rules above: review and understand everything you submit, credit the AI tool as described, and make sure the tests pass.
