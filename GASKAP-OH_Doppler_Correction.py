#!/usr/bin/env python3

################################################################################
# Create a Doppler-correction FITS map for every spatial pixel in an GASKAP-OH cube
# Output:
#   - Same spatial grid as input FITS
#   - Same FITS header retained
#   - Output cube contains Doppler correction values (km/s)
#   - Only one spectral channel
#
# Usage:  python make_doppler_map.py input_cube.fits output_doppler_map.fits
#
################################################################################

import sys
import numpy as np

from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
from datetime import datetime, timedelta


################################################################################
############## Read command line arguments

if len(sys.argv) != 3:
    print("\nUsage:")
    print("python make_doppler_map.py input_cube.fits output_doppler_map.fits\n")
    sys.exit(1)

input_fits = sys.argv[1]
output_fits = sys.argv[2]


################################################################################
############## Open FITS file

hdul = fits.open(input_fits)
header = hdul[0].header

print("\nLoaded FITS:")
print(input_fits)

################################################################################
############## Extract required values from header

Field_center_ra  = header["FIELDRA"]
Field_center_dec = header["FIELDDEC"]

date_obs = header["DATE-OBS"]

Obs_Start_date = date_obs.split("T")[0]
Obs_Start_time = date_obs.split("T")[1]

Obs_duration = float(header["DURATION"])   # in seconds

print("\nObservation Info:")
print("Field Center RA  :", Field_center_ra)
print("Field Center DEC :", Field_center_dec)
print("Obs Start Date   :", Obs_Start_date)
print("Obs Start Time   :", Obs_Start_time)
print("Obs Duration(s)  :", Obs_duration)

################################################################################
############## Convert field center to degrees

field_center_coord = SkyCoord( Field_center_ra, Field_center_dec, unit=(u.hourangle, u.deg), frame='icrs')

field_center_ra_deg  = field_center_coord.ra.deg
field_center_dec_deg = field_center_coord.dec.deg

################################################################################
############## Observation start MJD

obs_start_isot = Obs_Start_date + "T" + Obs_Start_time

obs_time = Time(obs_start_isot, format='isot', scale='utc')
obs_start_mjd = obs_time.mjd

################################################################################
############## Determine hour sampling automatically, using standard nearest-integer rounding

obs_duration_hours = Obs_duration / 3600.0

max_hour = int(obs_duration_hours + 0.5)
time_offsets = np.arange(0, max_hour + 1) / 24.0

#print("\nTime offsets used (hours):")
#print(np.arange(0, max_hour + 1))

################################################################################
#################  velocity correction code:

askap = EarthLocation('116d37m53.1s','-26d41m49.202s',360.99*u.m)

# LSRK velocity in the direction of the source
direction = SkyCoord('18h00m00s', '30d00m00s', frame='icrs')
velocity = 20     # *u.km/u.s
uvw_lsr = direction.galactic.cartesian
speedlight = 299792.458  #m/s

def getObsVel(mjd,ra,dec):
    """ mjd - mjd epoch as float in days; ra,dec - coordinates in deg """
    sc = SkyCoord(ra,dec,frame='icrs',unit='deg')
    time=Time(mjd,format='mjd',scale='utc')
    vel = sc.radial_velocity_correction('barycentric',obstime=time, location=askap).to(u.km/u.s).value
    vel += sc.galactic.cartesian.dot(uvw_lsr)*velocity

    return vel


################################################################################
############## Calculate average field-center velocity

print("\nCalculating field-center average velocity...")

field_velocities = []
for toff in time_offsets:
    vel = getObsVel(obs_start_mjd + toff, field_center_ra_deg, field_center_dec_deg)
    field_velocities.append(vel)

avg_field_velocity = np.mean(field_velocities)

#print("Average field-center velocity = %.6f km/s" % avg_field_velocity)

################################################################################
############## Build WCS and Image dimensions

wcs_full = WCS(header)

nx = header["NAXIS1"]
ny = header["NAXIS2"]

#print("\nImage size:")
#print("NAXIS1 =", nx)
#print("NAXIS2 =", ny)

print("\nGenerating sky coordinates for all pixels...")

y_pix, x_pix = np.indices((ny, nx))

########## Convert pixel to world coordinates
##### FITS axes: axis1 = GLON; axis2 = GLAT; axis3 = STOKES; axis4 = FREQ

world = wcs_full.pixel_to_world_values(x_pix, y_pix, np.zeros_like(x_pix), np.zeros_like(x_pix))

glon = world[0]
glat = world[1]

################################################################################
############## Convert Galactic -> ICRS

#print("Converting Galactic coordinates to RA/DEC...")

coords_gal = SkyCoord(l=glon * u.deg,b=glat * u.deg,frame='galactic')
coords_icrs = coords_gal.icrs
ra_map  = coords_icrs.ra.deg
dec_map = coords_icrs.dec.deg

################################################################################
############## Create Doppler correction map

#print("\nCalculating Doppler correction map...")

doppler_map = np.zeros((ny, nx), dtype=np.float32)

################################################################################
############## Loop over observation times. I'm gonna accumulate velocities and average at end

velocity_sum = np.zeros((ny, nx), dtype=np.float32)

for i, toff in enumerate(time_offsets):

    #print(f"Processing time offset {i+1}/{len(time_offsets)}")
    mjd_now = obs_start_mjd + toff

    ###########################################################################
    ############## Compute velocity map for this time
    
    vel_map = np.zeros((ny, nx), dtype=np.float32)

    #### processing row-by-row, to avoid huge arrays processing at once.

    for row in range(ny):
        #if row % 200 == 0:
        #    print(f" Processing Row {row}/{ny}")       # print progress to see if everything working fine

        sc = SkyCoord(ra_map[row] * u.deg, dec_map[row] * u.deg, frame='icrs')
        time = Time(mjd_now, format='mjd', scale='utc')

        barycorr = sc.radial_velocity_correction('barycentric', obstime=time, location=askap).to(u.km/u.s).value
        lsr_term = sc.galactic.cartesian.dot(uvw_lsr) * velocity
        vel_map[row] = barycorr + lsr_term

    velocity_sum += vel_map

    print(f" Processed {toff}-hr interval, moving to next interval")       # print progress to see if everything working fine

################################################################################
############## Average over times
avg_velocity_map = velocity_sum / len(time_offsets)

############## Doppler correction relative to field center
doppler_map = avg_velocity_map - avg_field_velocity

############## Prepare output FITS
print("\nPreparing output FITS...")
new_header = header.copy()

################################################################################
############## Force cube to single frequency channel
############## Output data shape: Original: (freq, stokes, y, x); New: (1, 1, y, x)

new_header["NAXIS4"] = 1

############## Pixel values are Doppler velocity correction, in km/s
new_header["BUNIT"] = "km/s"

output_data = doppler_map[np.newaxis, np.newaxis, :, :]

############## Write FITS
hdu = fits.PrimaryHDU(data=output_data, header=new_header)
hdu.writeto(output_fits, overwrite=True)

print("\nDone.")
print("Output written to:")
print(output_fits)
