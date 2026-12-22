# Development and provenance

This is a new portfolio reference implementation prepared with AI assistance.
It is not a release of former-employer software. The included demo fixtures
are generated deterministically and are explicitly synthetic.

Install with `python -m pip install -e '.[dev]'`, then run `python -m pytest -q`.
Run `python -m insar_lab --help` for commands. Output directories must be fresh.

Before presenting this as your work, review the code, reproduce the results,
and be ready to explain its numerical methods, trade-offs and limitations.
Real-data validation and domain-specific acceptance criteria remain future work.

GitHub Actions runs the tests and synthetic demo; see the README badge and Actions
tab for current results. Docker packaging is provided, but the container has not
been locally built or executed.
Code is MIT; external datasets and model weights retain their own licenses.
