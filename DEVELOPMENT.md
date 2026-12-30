# Development notes

This is separate from the software I worked on at previous employers.

The demo data is simulated. `examples/ancona` uses a real displacement product.

Still to do: compare with independent measurements (GNSS, levelling or inclinometers), model motion
that is not steady, and set pass/fail limits for a real monitoring job.

To work on it, install with `python -m pip install -e '.[dev]'` and run `python -m pytest -q`.
`python -m insar_lab --help` lists the commands. Each run needs a new output folder.

There is a Dockerfile, but I have not built or run the container yet.
The code is MIT. Data and model weights from others keep their own licences.
