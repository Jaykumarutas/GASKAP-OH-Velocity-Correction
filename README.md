# GASKAP-OH Doppler Correction Map Generator

A Python script that generates a per-pixel Doppler velocity correction map for GASKAP-OH FITS cubes. For every spatial pixel in the input cube, it computes the LSRK velocity correction (relative to the field center), averaged over the duration of the observation, and writes it out as a single-channel FITS map.

## What it does

1. Reads observation metadata (field center RA/Dec, observation start time, and duration) from the input FITS header.
2. Builds a set of hourly time samples spanning the observation (rounded to the nearest hour).
3. For each spatial pixel, computes the LSRK velocity, at each time sample, using ASKAP's location.
4. Averages the per-pixel velocities over all time samples, then subtracts the average field-center velocity to get a Doppler correction relative to field center.
5. Writes the result to a new FITS file with the same WCS/spatial grid and header as the input, collapsed to a single spectral channel. Pixel values are the Doppler correction in **km/s**.

## Requirements

- Python 3
- [astropy](https://www.astropy.org/)
- [numpy](https://numpy.org/)

Install dependencies with:

```bash
pip install astropy numpy
```

## Usage

```bash
python make_doppler_map.py input_cube.fits output_doppler_map.fits
```

- `input_cube.fits` — Input GASKAP-OH FITS cube. Must contain the header keywords `FIELDRA`, `FIELDDEC`, `DATE-OBS`, and `DURATION`.
- `output_doppler_map.fits` — Path to write the output Doppler correction map to.

## Input requirements

The input FITS cube's primary header must include:

| Keyword     | Description                                      |
|-------------|---------------------------------------------------|
| `FIELDRA`   | Field center right ascension (hourangle string)   |
| `FIELDDEC`  | Field center declination (degrees string)         |
| `DATE-OBS`  | Observation start time, ISO format (`YYYY-MM-DDTHH:MM:SS`) |
| `DURATION`  | Observation duration, in seconds                  |

The cube's spatial/spectral axes are assumed to follow the order `(FREQ, STOKES, GLAT, GLON)` (FITS axis order 1–4: `GLON, GLAT, STOKES, FREQ`), consistent with GASKAP-OH cubes.

## Output

- A FITS file with the same spatial WCS as the input.
- Collapsed to a single spectral channel (`NAXIS4 = 1`).
- Pixel values are the Doppler velocity correction in **km/s** (`BUNIT = 'km/s'`), to be applied to that pixel to correct to the LSR/barycentric frame relative to the field center.

## Notes

- The barycentric correction term uses ASKAP's Earth location and `astropy`'s `radial_velocity_correction`.
- The LSR term uses a fixed direction/velocity (`18h00m00s +30d00m00s`, 20 km/s) projected onto each pixel's Galactic Cartesian coordinates.
- Because the per-pixel velocity is computed row-by-row for every hourly time sample, runtime scales with image size and observation duration; large cubes with long observations will take longer to process.

## Author

Written by **[Dr. Jayender Kumar]** (jayender.kumar@csiro.au).

## License

This project is licensed under the BSD 3-Clause License — see the LICENSE file for details.
