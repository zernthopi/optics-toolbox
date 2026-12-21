# Optics Toolbox

<p align="center"><img src="logo.svg" alt="Optics Toolbox logo" width="300"></p>

A static web app (HTML + JavaScript, no build step) for optical engineering and astronomical instrumentation. The home page (`#home`, the default) presents the modules; the logo in the top bar always leads back to it.

- **Plane-parallel plate** (`#plate`): exact aberrations of a plate in a converging beam (all-order wavefront, Zernike decomposition, spot diagram, FFT PSF, chromatic effects, comparison with third-order Seidel theory).
- **Defocus** (`#defocus`): wavefront error, Strehl ratio and depth of focus of a beam at F/# focused Δz from the detector; diffracted beam around focus with a scan plane, PSF cuts and the blur of a test image.
- **Angles and sampling** (`#angles`): rad, °, ′, ″, mas, µas, h m s, λ/D, focal-plane and pixel units from D and F/#, solid angle; Airy PSF on the pixel grid, radial profile, encircled energy and optical/pixel/system MTF.
- **Strehl and r₀** (`#strehl`): Maréchal approximation and wavelength scaling, r₀, seeing, τ₀, θ₀, Noll residual after J corrected modes; live turbulence with short- and long-exposure PSFs, azimuthal profile, FWHM and centroid; wavefront error budget.
- **Modal bases** (`#zernike`): Zernike polynomials (first 200 Noll modes), Fourier modes and Karhunen–Loève modes of a deformable mirror; linear combinations, 2D map, 3D surface, interferogram, PSF; one wavefront fitted in the three bases with fitting errors.
- **2D Fourier** (`#fourier`): draw on a pixel grid (brush, rectangle, ellipse, triangle, pen, subtract mode) and see its 2D Fourier transform live; convolution played pixel by pixel; cross-correlation; pupil autocorrelation (OTF).
- **Talbot** (`#talbot`): Talbot carpet of a grating, and propagation of a phase defect (deformable-mirror print-through) out of the pupil plane.
- **Fibre** (`#fibre`): injection sizing, far-field response to a drawn input image and pupil after azimuthal scrambling, FRD and NA losses, and FRD equivalences between FWHM, %EE and output F/#.

## Offline use

`optics-toolbox-offline.html` is the whole app in one file, with KaTeX and its fonts embedded. Download it (button in the top bar of the hosted site) and open it in any browser, no connection needed.

The hosted version (`index.html`) loads KaTeX from cdnjs.
