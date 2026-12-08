# Boîte à outils optique

Application web statique (HTML + JavaScript, sans dépendance) pour l'ingénierie optique et l'instrumentation astronomique.

- **Lame à faces parallèles** : aberrations exactes d'une lame plane dans un faisceau convergent (front d'onde à tous les ordres, Zernike, spot diagram, chromatisme, comparaison Seidel).
- **Angles et plate scale** : rad, °, ′, ″, mas, µas, h m s, λ/D, plan focal et pixels selon D et F/#, angle solide.
- **Strehl et r₀** : Maréchal, mise à l'échelle en λ, r₀, seeing, τ₀, θ₀, résidu de Noll après J modes corrigés.
- **Zernike** : 200 premiers modes de Noll, formules, rapports PV/RMS, carte 2D, surface 3D, PSF par FFT et Strehl.

Chaque outil a son lien direct : `#lame`, `#angles`, `#strehl`, `#zernike`.

Pour l'utiliser en local, il suffit d'ouvrir `index.html` dans un navigateur.
