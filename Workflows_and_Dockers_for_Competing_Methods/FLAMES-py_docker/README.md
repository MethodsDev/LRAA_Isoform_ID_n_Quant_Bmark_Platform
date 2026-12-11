# FLAMES-py Wrapper Notes

This wrapper runs the legacy `FLAMES-py` pipeline through `FLAMES-runner.py`.

## Strand-Specificity Handling

The wrapper switches between two bundled JSON config files:

- `flames.pbio.config.json`
- `flames.ont.config.json`

Despite those filenames, the two config files differ only in the value of:

- `isoform_parameters.strand_specific`

That is:

- `flames.pbio.config.json` sets `"strand_specific": 1`
- `flames.ont.config.json` sets `"strand_specific": 0`

No other parameters differ between the two files.

## Practical Interpretation

Because the configs differ only by `strand_specific`, select them by the library strandedness you want FLAMES to assume, not by the name of the sequencing technology:

- use the `strand_specific = 1` config for strand-specific libraries
- use the `strand_specific = 0` config for non-strand-specific libraries

The filenames are historical labels kept for convenience. They do not mean that the wrapper applies other PacBio-specific or ONT-specific parameters.

## Recommendation

If this wrapper is revised, the config selection should be named and documented by strandedness, not technology, since strandedness is the only difference between the bundled configs.
