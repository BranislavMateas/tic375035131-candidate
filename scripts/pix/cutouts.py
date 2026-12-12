"""Select an unambiguous cached TessCut image for TIC 375035131."""
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits

TARGET = SkyCoord(99.647286, -62.560481, unit='deg')


def find_target_cutout(cache_dir, sector):
    """Match the sector and requested sky position, allowing 2 arcsec for rounding and motion."""
    matches = []
    for path in Path(cache_dir).glob(f'tess-s{sector:04d}-*_22x22_astrocut.fits'):
        header = fits.getheader(path)
        if header.get('SECTOR') != sector or 'RA_OBJ' not in header or 'DEC_OBJ' not in header:
            continue
        center = SkyCoord(header['RA_OBJ'], header['DEC_OBJ'], unit='deg')
        if TARGET.separation(center).arcsec <= 2:
            matches.append(path)
    if len(matches) != 1:
        raise ValueError(f'Expected one TIC 375035131 cutout in sector {sector}, found {len(matches)}')
    return matches[0]
