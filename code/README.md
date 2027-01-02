# The programs

These are the search engines and checkers behind the finds in `data/finds.csv`. We cleaned them up, put a comment on top of each and took our own folder names out. They are here so that you can read exactly what we did. They are not a finished package.

**How far they were tried.** The searches ran with the original versions. After the clean-up we ran most programs again on data that we had already downloaded. The last column says which. We did not run the parts that talk to the network again, except for `companion_gap.py`.

## What you need

We used Python 3.13 with numpy, scipy and astropy. Some programs also need matplotlib (pictures), pandas, numba (speed), tess-point (which TESS sector saw the star), pyerfa (`far_orbit_fit.py`), pyarrow and datafusion (`gaia_positions.py`) or VBMicrolensing (`lens_model.py`).

Folders are set by names in the environment. Without them each program looks in the current folder.

| Setting | What it points to |
|---|---|
| PLANET_DATA | where TESS light is kept |
| PLANET_SPEEDS, PLANET_EXTRA_SPEEDS | speeds from DACE, one file per star, and an extra table |
| LENS_DATA | light curves from KMTNet |
| GAIA_DATA | list of ESA's files and what was read from them |
| SPHEREX_SPECTRA, SPHEREX_BLUR, GALAXY_SPECTRA | measured spectra, the blur maps, and shapes of galaxies |
| DWARF_LIBRARY | spectra of known failed stars |
| MOVING_DOTS, PLANET_VECTORS | tables of dots, and the places of the planets |

`python tess_light.py --help` shows how the easiest one is used. The other programs explain themselves in the text on top of the file.

## Light and dips

| Program | What it does | What it needs | Tried after the clean-up |
|---|---|---|---|
| `tess_light.py` | fetches the light of a star from NASA and lays its dips on top of each other | nothing: it downloads what it needs | ran on 3 stars |
| `where_is_the_dip.py` | finds the spot on the sky where the light goes missing | nothing: it downloads what it needs | ran on 1 star with six dips: the light goes missing 0.3 arcseconds from it, error 0.4 |
| `dip_shape.py` | width of the body, length of the dip, does it graze | the light from `tess_light.py` | ran on 1 star |
| `rare_dips.py` | finds single dips of 2 to 16 hours | the light from `tess_light.py` | ran on 1 star with three dips of 0.1%: found one, missed two, and marked one false one |
| `dip_times.py` | times every dip and looks for early and late ones | the light, and a table of known dips | ran on 1 star |

## Star speeds

| Program | What it does | What it needs | Tried after the clean-up |
|---|---|---|---|
| `speed_engine.py` | reads speeds, makes nightly means, fits, shuffles | files from DACE | used by the next one |
| `speed_search.py` | looks for steady swings without any hint | files from DACE | ran on 1 star, gave the lap in the catalog |
| `weigh_on_dip_clock.py` | does the star swing in step with its dips? | files from DACE, and a table of dips | ran on 1 star, with the right and a wrong lap |
| `one_dip_and_speeds.py` | which laps are left for a body with one or a few dips? | the light and the speeds | ran on TIC 279475245: of the 84 laps that fit its three dips it kept one, 508.148 days, the one in the catalog |
| `weight_limit.py` | how heavy may the body be? | nights as arrays | its own check gives 12.5 m/s for Jupiter and the Sun |

## Star positions

| Program | What it does | What it needs | Tried after the clean-up |
|---|---|---|---|
| `gaia_positions.py` | reads the raw positions of one star from ESA's server | a list of the server's files | read one star from our own copy. The download was not tried again |
| `gaia_orbits.py` | fits a straight path, a bent one and an orbit | the output of `gaia_positions.py` | ran on 1 star: same lap as the original program (205.19 days) |

## Flares that bend light

| Program | What it does | What it needs | Tried after the clean-up |
|---|---|---|---|
| `lens_curves.py` | reads KMTNet's light curves and fits a plain hill | files from KMTNet | used by `lens_search.py` |
| `lens_search.py` | looks for a short kink on the hill | files from KMTNet | ran on KMT-2024-BLG-1967, with a first guess at the hill: found the kink |
| `lens_model.py` | one star, two far stars, or a star with a planet? | files from KMTNet | ran on the same star: the planet wins, as in the catalog |

## Failed stars and pairs

| Program | What it does | What it needs | Tried after the clean-up |
|---|---|---|---|
| `spherex_fit.py` | brightness of a faint dot in every color of SPHEREx | small pictures and blur maps from SPHEREx | ran on 1 object: same numbers as the original program |
| `compare_spectra.py` | failed star, galaxy, quasar or dust? | spectra of known objects | ran on 1 object against 46 known ones: same numbers as the original program |
| `webb_search.py` | failed stars among Webb's spectra | spectra from the DAWN archive | ran on 22 spectra from our own copy: the failed star in our catalog wins by a gain of 71 |
| `wide_pairs.py` | do two bodies travel together? | tables of motions and distances | ran on the full tables: the same 37 pairs as the original program |
| `companion_gap.py` | angle and gap between a star and a faint dot beside it, with made-up dots for the error | a picture from UKIRT, VISTA, the Dark Energy Camera or Mosaic-3 (it can fetch the first two itself), the star's numbers, and a table of the Gaia stars around it | ran on 22 pictures of 12 pairs from three telescopes, and fetched two stars again: same numbers as the original program. Not tried on Mosaic-3 |
| `companion_ride.py` | does the dot move with the star, or does it stand still on the sky? | `data/companion_measurements.txt` and `data/star_motions.csv` | ran on all 117 pairs: same sums as the original program |
| `sky_tools.py` | places on the sky, sky maps, and a reader for FITS pictures | nothing | used by the two above |

## Third stars and small worlds

| Program | What it does | What it needs | Tried after the clean-up |
|---|---|---|---|
| `three_stars.py` | moves three stars and lists their eclipses | nothing | ran on a made-up system, against a plain textbook program: the stars end at the same places after 1,015 days |
| `far_link.py` | joins dots that move from night to night | tables of dots from NOIRLab | ran on a made-up sky: found the one world that we had hidden among 9,500 dots |
| `far_orbit_fit.py` | orbit of a small world from its dots | nothing | ran on a made-up small world: its orbit came back |
| `far_orbits_check.py` | the skeptic's own version of the same thing | places of the planets from JPL Horizons | ran on the same made-up world: same answer |

## House work

| Program | What it does | What it needs | Tried after the clean-up |
|---|---|---|---|
| `csv_to_json.py` | writes `data/finds.json` and `data/counts.json` from `data/finds.csv` | nothing | used for this release |

## What is not here

Three searches used programs that are too long to clean up well: the search for planets with two suns, the judge of ESA's list of crossings, and the hunter for fast dips. `METHOD.md` describes them. Our downloads are not here either, because they belong to the archives. The programs of other people that we used are named in `DATA_CREDITS.md`.

The license of these programs is MIT.
