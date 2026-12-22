# Optics Toolbox

<p align="center"><img src="logo.svg" alt="Optics Toolbox logo" width="300"></p>

A static web app (HTML + JavaScript, no build step) for optical engineering and astronomical instrumentation. The home page (`#home`, the default) presents the modules; the logo in the top bar always leads back to it.

- **Plane-parallel plate** (`#plate`): exact aberrations of a plate in a converging beam (all-order wavefront, Zernike decomposition, spot diagram, FFT PSF, chromatic effects, comparison with third-order Seidel theory).
- **Defocus** (`#defocus`): wavefront error, Strehl ratio and depth of focus of a beam at F/# focused Δz from the detector; diffracted beam around focus with a scan plane, PSF cuts and the blur of a test image.
- **Angles and sampling** (`#angles`): rad, °, ′, ″, mas, µas, h m s, λ/D, focal-plane and pixel units from D and F/#, solid angle; Airy PSF on the pixel grid, radial profile, encircled energy and optical/pixel/system MTF.
- **Strehl, r₀ and photon budget** (`#strehl`, `#photons` jumps to the photon budget): Maréchal approximation and wavelength scaling, r₀, seeing, τ₀, θ₀ at the zenith angle, Noll residual after J corrected modes; wavefront sensor photon budget (source magnitude in Vega or AB across U to K, low-resolution Atacama atmosphere model or a loaded curve such as ESO SkyCalc, optical train, detector QE, frame rate, DM and subaperture geometry with M1 and DM diameters, results per band); full AO error budget (fitting, aliasing, servo lag, WFS noise, anisoplanatism, differential refraction, NCPA, telescope, calibration, low-wind effect, scintillation, jitter) with estimates linked to the photon budget, and one table of results band by band (turbulence, Strehl ratios, source magnitudes, WFS photons and noise).
- **Turbulence simulator** (`#turb`): a plane wave through drifting turbulent cells, a moving von Kármán phase screen, short- and long-exposure PSFs, Strehl over time, azimuthally averaged PSF with FWHM, tip-tilt correction and centre of gravity.
- **Modal bases** (`#zernike`): Zernike polynomials (first 200 Noll modes), Fourier modes and Karhunen–Loève modes of a deformable mirror; linear combinations, 2D map, 3D surface, interferogram, PSF; one wavefront fitted in the three bases with fitting errors.
- **2D Fourier** (`#fourier`): draw on a pixel grid (brush, rectangle, ellipse, triangle, pen, subtract mode) and see its 2D Fourier transform live; convolution played pixel by pixel; cross-correlation; pupil autocorrelation (OTF).
- **Spatial filtering** (`#spatial`): 4f system with a chosen or loaded image (amplitude or phase object), its Fourier transform, a mask drawn with the drawing tools or started from presets (low-pass, high-pass, band-pass, slits, dark field, Zernike phase contrast), the filtered image, the light lost and the power spectral density before and after.
- **Talbot and diffraction regimes** (`#talbot`): animated wave crests of a plane wave diffracted by a slit, two slits or a grating; intensity from the near field to the far field versus the Fresnel number; exact plane-wave (angular spectrum), Fresnel and Fraunhofer profiles compared; Talbot carpet of a grating (with a sketch of the grating and its duty cycle); propagation of a phase defect (deformable-mirror print-through) out of the pupil plane; formulas and references.
- **Fibre** (`#fibre`): injection sizing, far-field response to a drawn input image and pupil after azimuthal scrambling, FRD and NA losses, and FRD equivalences between FWHM, %EE and output F/#.
- **Glass map** (`#glass`): 1609 optical glasses from SCHOTT, OHARA, HOYA, CDGM, SUMITA and HIKARI on the n<sub>d</sub>–V<sub>d</sub>, n<sub>e</sub>–V<sub>e</sub>, P<sub>g,F</sub> and ΔP<sub>g,F</sub> diagrams; index at any wavelength, dn/dT, internal transmittance, comparison of up to six glasses and the nearest equivalents across catalogues. Data: refractiveindex.info database (CC0 1.0), from the manufacturers' catalogues.

## Offline use

`optics-toolbox-offline.html` is the whole app in one file, with KaTeX and its fonts embedded. Download it (button in the top bar of the hosted site) and open it in any browser, no connection needed.

The hosted version (`index.html`) loads KaTeX from cdnjs.
