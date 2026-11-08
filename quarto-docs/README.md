This directory contains the Quarto source of the documentation under `/docs/`.

To generate the documentation, run
```bash
./render.sh
```
from this directory.

Prerequisites:

-   [Quarto](https://quarto.org/)
-   [uv](https://docs.astral.sh/uv/)
-   [Matlab](https://www.mathworks.com/products/matlab.html)
-   [SPM12](https://www.fil.ion.ucl.ac.uk/spm/software/spm12/)
-   [Inkscape](https://inkscape.org/)
-   An environment providing standard Unix utilities (`bash`, `rm` and `grep`).

The Python packages needed to run Matlab code, including [MKernel](https://github.com/allefeld/mkernel), are defined in `pyproject.toml`, and uv installs them into `.venv/` automatically. If the Matlab release or its installation directory changes, adapt the version of `matlabengine` and the `LD_LIBRARY_PATH` setting in that file.
 
 This version of the documentation was created with Quarto 1.5.56, MKernel 1.1.0, Matlab 2024a, CvCrossManova 1.0.0, SPM12 r7771, and Inkscape 1.2.2.