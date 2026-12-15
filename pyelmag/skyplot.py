"""
Sky maps of an EventList in real sky coordinates (astropy WCS).

ELMAG gives every photon an offset (thx, thy) from the source on the sky.
Here these offsets are placed around the true source position and
histogrammed on a WCS grid in equatorial (RA/Dec, 'icrs') or galactic
coordinates:

    >>> from pyelmag import skyplot
    >>> data, wcs = skyplot.sky_map(ev, "1ES 0229+200", frame="icrs", e_min=1e9, e_max=1e10)
    >>> ax, im = skyplot.plot_sky_map(ev, (43.06, 20.29), frame="icrs",
    ...                               e_min=1e9, e_max=1e10, cmap="magma", norm="log")

The same is available as ev.sky_map(...) and ev.plot_sky_map(...).

Orientation: ELMAG's thx axis lies in the plane of the line of sight and the
jet axis; for a misaligned jet the halo is shifted towards +thx. Which
direction that is on the sky is not known to the simulation, so it is a
parameter: position_angle = position angle of +thx, in degrees from north
through east (default 90: +thx points east). +thy is at position_angle - 90
(default: north). For statistically isotropic fields only the jet direction
matters; the handedness only matters for helical fields.
"""
from __future__ import annotations

import numpy as np


def source_coord(source, frame: str = "icrs"):
    """SkyCoord of the source in `frame` ('icrs' or 'galactic').

    source : astropy SkyCoord; (lon, lat) in deg in `frame` (RA/Dec for
        'icrs', l/b for 'galactic'); or an object name, resolved with
        SkyCoord.from_name (needs internet access)
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    if isinstance(source, SkyCoord):
        c = source
    elif isinstance(source, str):
        c = SkyCoord.from_name(source)           # Sesame name resolver (online)
    else:
        lon, lat = source
        c = SkyCoord(lon * u.deg, lat * u.deg, frame=frame)
    return c.transform_to(frame)


def make_wcs(center, width_deg: float = 10.0, pixel_deg: float = 0.05,
             projection: str = "TAN"):
    """WCS of a square map of width_deg centred on `center` (a SkyCoord in
    'icrs' or 'galactic'); returns (wcs, n_pix)."""
    from astropy.wcs import WCS
    n = int(np.ceil(width_deg / pixel_deg))
    w = WCS(naxis=2)
    if center.frame.name == "galactic":
        w.wcs.ctype = [f"GLON-{projection}", f"GLAT-{projection}"]
        w.wcs.crval = [center.l.deg, center.b.deg]
    else:
        w.wcs.ctype = [f"RA---{projection}", f"DEC--{projection}"]
        w.wcs.crval = [center.ra.deg, center.dec.deg]
        w.wcs.radesys = "ICRS"
    w.wcs.crpix = [(n + 1) / 2, (n + 1) / 2]     # FITS pixels count from 1; centre of the map
    w.wcs.cdelt = [-pixel_deg, pixel_deg]        # longitude increases to the left (east)
    w.wcs.cunit = ["deg", "deg"]
    return w, n


def event_coords(ev, center, position_angle: float = 90.0):
    """Sky coordinates of all events of ev around the source `center`.

    Exact on the sphere: each photon is placed at angular distance
    theta = sqrt(thx^2 + thy^2) from the source, in the direction
    position_angle - atan2(thy, thx) (east of north).
    """
    import astropy.units as u
    theta = np.hypot(ev.thx, ev.thy)
    # direction of the offset: +thx at position_angle, +thy 90 deg further
    # counter-clockwise on the sky image (i.e. towards smaller position angle)
    pa = position_angle - np.degrees(np.arctan2(ev.thy, ev.thx))
    return center.directional_offset_by(pa * u.deg, theta * u.deg)


def sky_map(ev, source, frame: str = "icrs", width_deg: float = 10.0,
            pixel_deg: float = 0.05, projection: str = "TAN",
            position_angle: float = 90.0, energy_weighted: bool = False,
            per_sr: bool = False, **cuts):
    """Histogram of the events of ev on a WCS grid centred on the source.

    Parameters
    ----------
    ev : EventList
        The events.
    source : SkyCoord, tuple or str
        Source position: a SkyCoord, ``(lon, lat)`` in deg in `frame`, or a
        name (online lookup).
    frame : str
        ``'icrs'`` (RA/Dec) or ``'galactic'``.
    width_deg, pixel_deg : float
        Map size and pixel size [deg].
    projection : str
        FITS projection code, e.g. ``'TAN'``, ``'CAR'``, ``'AIT'``.
    position_angle : float
        Orientation of +thx on the sky [deg, east of north].
    energy_weighted : bool
        Weight with E (energy-flux map, eV per primary).
    per_sr : bool
        Divide by the pixel solid angle (map per sr).
    **cuts
        Passed to :meth:`EventList.cut`: e_min, e_max [eV], theta_max [deg],
        dt_max, dt_min [yr], photons_only.

    Returns
    -------
    data : numpy.ndarray
        ``data[y, x]`` (numpy image order) per primary.
    wcs : astropy.wcs.WCS
        The map's WCS. Save as FITS with
        ``fits.PrimaryHDU(data, header=wcs.to_header()).writeto("map.fits")``.
    """
    from astropy.wcs.utils import proj_plane_pixel_area
    center = source_coord(source, frame)
    wcs, n = make_wcs(center, width_deg, pixel_deg, projection)
    sel = ev.cut(**cuts)
    px, py = wcs.world_to_pixel(event_coords(sel, center, position_angle))   # 0-based pixel coords
    w = sel.w * (sel.e if energy_weighted else 1.0)
    edges = np.arange(n + 1) - 0.5               # pixel i covers [i - 0.5, i + 0.5)
    # rows = y, columns = x, the order imshow and FITS expect
    data, _, _ = np.histogram2d(py, px, [edges, edges], weights=w)
    data /= max(ev.n_primaries, 1)
    if per_sr:
        data /= proj_plane_pixel_area(wcs) * (np.pi / 180) ** 2   # deg^2 -> sr (exact for the reference pixel)
    return data, wcs


def plot_sky_map(ev, source, frame: str = "icrs", width_deg: float = 10.0,
                 pixel_deg: float = 0.05, projection: str = "TAN",
                 position_angle: float = 90.0, energy_weighted: bool = False,
                 per_sr: bool = False, cuts: dict | None = None, ax=None,
                 colorbar: bool = True, mark_source: bool = True, grid: bool = True,
                 **imshow_kwargs):
    """Plot the sky map with matplotlib on WCS axes (astropy.visualization.wcsaxes).

    The map parameters are as for :func:`sky_map`; the event cuts are given
    as a dict, e.g. ``cuts=dict(e_min=1e9, e_max=1e10, dt_max=10)``. All
    other keyword arguments go to ``ax.imshow`` (e.g. ``cmap='magma'``,
    ``norm='log'``, ``vmin``, ``vmax``, ``interpolation='nearest'``).

    Parameters
    ----------
    ax : WCSAxes or None
        Existing WCSAxes with the same WCS, or None for a new figure.
    colorbar, mark_source, grid : bool
        Add a colour bar / a cross at the source / a coordinate grid.

    Returns
    -------
    ax, im, data, wcs
        The axes, the image, the map and its WCS.
    """
    import matplotlib.pyplot as plt
    data, wcs = sky_map(ev, source, frame, width_deg, pixel_deg, projection,
                        position_angle, energy_weighted, per_sr, **(cuts or {}))
    if ax is None:
        fig = plt.figure()
        ax = fig.add_subplot(projection=wcs)     # WCSAxes: axes labelled in sky coordinates
    imshow_kwargs.setdefault("origin", "lower")  # pixel (0, 0) at the bottom left
    imshow_kwargs.setdefault("interpolation", "nearest")
    if imshow_kwargs.get("norm") == "log":       # avoid log(0) for empty pixels
        positive = data[data > 0]
        imshow_kwargs.setdefault("vmin", positive.min() if positive.size else 1e-30)
    im = ax.imshow(data, **imshow_kwargs)
    if frame == "galactic":
        ax.set_xlabel("Galactic longitude"); ax.set_ylabel("Galactic latitude")
    else:
        ax.set_xlabel("RA"); ax.set_ylabel("Dec")
    if grid:
        ax.coords.grid(color="white", alpha=0.3, ls=":")
    if mark_source:
        c = source_coord(source, frame)
        lon, lat = (c.l.deg, c.b.deg) if frame == "galactic" else (c.ra.deg, c.dec.deg)
        # transform: interpret (lon, lat) in the map's world coordinates
        ax.plot(lon, lat, "+", color="cyan", ms=10, transform=ax.get_transform("world"))
    if colorbar:
        unit = "eV" if energy_weighted else "photons"
        unit += " / primary / " + ("sr" if per_sr else "pixel")
        plt.colorbar(im, ax=ax, label=unit)
    return ax, im, data, wcs
