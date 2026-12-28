# Third-party software and data

The academic terms for PATINA cover the original work of its contributors.
The components below retain their own licences, including all rights to
commercial use or redistribution that those licences independently grant.
Their presence here does not transfer ownership to the PATINA developers.

* The portable distribution contains CPython 3.10.20. See the Python
  [licence and history](https://docs.python.org/3.10/license.html) and
  [source releases](https://www.python.org/ftp/python/3.10.20/).
* Qt for Python (PySide6 and Shiboken 6.7.2) and Qt are loaded as separate
  replaceable libraries. See the [Qt for Python licence notices](https://doc.qt.io/qtforpython-6/licenses.html)
  and upstream source archives for [PySide](https://download.qt.io/official_releases/QtForPython/pyside6/PySide6-6.7.2-src/)
  and [Qt 6.7.2](https://download.qt.io/archive/qt/6.7/6.7.2/single/).
  For LGPL-covered libraries the GNU LGPL v3 incorporates the GPL v3.
  The complete application source is supplied in the repository. The
  desktop code can run with another compatible installation of these libraries.
* The packaged R runtime runs as an independent process. See runtime/R/COPYING,
  runtime/R/README and the DESCRIPTION files for individual R packages.
  [R 4.4.1 source](https://cran.r-project.org/src/base/R-4/R-4.4.1.tar.gz)
  and [archived package sources](https://cran.r-project.org/src/contrib/Archive/)
  are available from the R project. The portable manifest lists package versions.
* The Bootstrap Icons licence is in iterative_annotation_studio/resources/bootstrap-icons/LICENSE.
  Python packages include their upstream metadata and licence notices where
  supplied in the portable runtime. See the component inventory accompanying
  the distribution for names and versions.
* The bundled species-occurrence subset uses the WFO 2025-12 taxonomic
  backbone and project curation. See the manifest in resources/species_prior
  within the application. The demo includes a precomputed review project and a
  subset of inputs. Full PRPN and predicted spectral libraries are separate.
