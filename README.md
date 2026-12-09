# Optics Toolbox

A static web app (HTML + JavaScript, no build step) for optical engineering and astronomical instrumentation.

- **Plane-parallel plate**: exact aberrations of a plate in a converging beam (all-order wavefront, Zernike decomposition, spot diagram, chromatic effects, comparison with third-order Seidel theory).
- **Angles and sampling**: rad, °, ′, ″, mas, µas, h m s, λ/D, focal-plane and pixel units from D and F/#, solid angle; Airy PSF on the pixel grid, detected image, radial profile, encircled energy and optical/pixel/system MTF.
- **Strehl and r₀**: Maréchal approximation and wavelength scaling, r₀, seeing, τ₀, θ₀, Noll residual after J corrected modes; live turbulence (side view of a wavefront through turbulent cells, moving von Kármán phase screen, short- and long-exposure PSF and Strehl); TIPTOP-style wavefront error budget (RSS, Maréchal, jitter).
- **Zernike**: first 200 Noll modes with thumbnails and LaTeX formulas, PV/RMS ratios, 2D map, 3D surface, interferogram with tilt fringes, surface PSD, FFT PSF and Strehl ratio.
- **2D Fourier**: draw on a pixel grid (or start from a hexagon, segmented mirror, pupil, slits, grating) and see its 2D Fourier transform live; draw a digit and a kernel and watch the convolution run pixel by pixel; cross-correlate two drawn signals with cuts along x and y; slide a pupil over itself to build its autocorrelation, the OTF.

- **Fibre**: injection sizing (aperture on the sky, cones, NA, coupling, étendue, output beam and collimated pupil), far-field response to a drawn input image and pupil after azimuthal scrambling, FRD and NA losses (telecentricity tilt), and FRD equivalences between FWHM, %EE and output F/#.

Each tool has a direct link: `#plate`, `#angles`, `#strehl`, `#zernike`, `#fourier`, `#fibre`.

## Offline use

`optics-toolbox-offline.html` is the whole app in one file, with KaTeX and its fonts embedded. Download it (button in the top bar of the hosted site) and open it in any browser, no connection needed.

The hosted version (`index.html`) loads KaTeX from cdnjs.
