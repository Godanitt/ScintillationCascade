# Ar/stankov2022 — cascada de Ar puro

Base de todos los modelos con Ar. `reactions.csv` contiene las reacciones 289–409 de
[Stankov et al., PSST 31 (2022) 125002](https://doi.org/10.1088/1361-6595/ac9332) con sus
referencias y coeficientes (incluidos los estimados y las ramificaciones ya repartidas entre
niveles), más las filas 410–434 de los niveles J=1 resueltos (abajo). No se añaden tasas de
quenching total encima de esas transferencias.

Los niveles atómicos por encima de 2p1 se agrupan en `hl` como en la tabla 1 de Stankov; `hl`
decae colisionalmente (Ar) **a 2p1** (fila 289, k = 1·10⁻¹⁷ m³/s, estimada), radiativamente a 1s/2p
y por escape resonante efectivo al fundamental.

## Niveles resueltos fuera de hl

Los niveles J=1 3d[1/2]₁ (3d5), 5s[3/2]₁ (2s4), 3d[3/2]₁ (3d2), 5s′[1/2]₁ (2s2) y
3d′[3/2]₁ (3s1′) son los que se pueblan por transiciones permitidas desde el fundamental (tabla V de
[Ballou, Lin y Fajen, PRA 8, 1797 (1973)](https://doi.org/10.1103/PhysRevA.8.1797)). Juntos son
~28 % de la población que iría a `hl` en los histogramas de Garfield (~10 % de las excitaciones de Ar).

Cada uno lleva **solo** los canales de esa tabla: las transiciones radiativas a 2p con F_ij ≥ 0,01,
25 en total, líneas IR de 1048 a 2099 nm. No tienen colisión con Ar, escape resonante ni quenching.
La ramificación es la F_ij renormalizada a 1 por nivel (las sumas son 0,89–1,00). La tasa total de
cada nivel es la suma de los A a 2p de
[NIST ASD](https://physics.nist.gov/PhysRefData/ASD/lines_form.html) (consultada el 2026-11-13):
3d5 7,78·10⁶, 2s4 2,06·10⁷, 3d2 1,63·10⁷, 2s2 2,02·10⁷ y 3s1′ 1,76·10⁷ s⁻¹. Como no hay canales que
compitan, esa escala solo cambia los tiempos de emisión, nunca la ramificación ni los rendimientos.

## Mapeo de niveles (regla `argon`)

`cascade/levels.py:ar_state` (igual para Garfield y Degrad): `EXC 1S2–1S5` y `EXC 2P1–2P10`
conservan su estado; `3D5`, `2S4`, `3D2`, `2S2` y `3S1!` (no `3S1!!`, `3S1!!!`, `3S1!!!!`) van a
sus estados resueltos; cualquier otro `EXC` por encima de 2p1 (13,4801 eV) va a `Ar_hl`. Un nivel de
excitación poblado que no se pueda identificar detiene la lectura.

## Tasas

Gas ideal, `n = p·1e5 / (k_B·T)` en m⁻³ (a 1 bar y 300 K, n_Ar = 2,41432·10²⁵ m⁻³). Leyes `A`,
`C/sqrt(d_m)` y `k` por densidades parciales, con comprobación de orden frente a unidades. Cambiar T
cambia las densidades; no se inventa dependencia térmica de los coeficientes (válidos ~300 K).

Las reacciones 359, 360 y 391 son **tasas efectivas de escape** `C/sqrt(gap)` (atrapamiento
resonante); dependen de la geometría y no son coeficientes de Einstein intrínsecos. No se modela
transporte de fotones, paredes, impurezas ni recombinación. La red supone un baño fijo y
excitaciones independientes.

## Espectroscopía

Las líneas 1s→fundamental y 2p→1s usan longitudes de onda Ritz **en vacío**,
`λ = 1e7 / (E_sup − E_inf)` con las energías de
[NIST Handbook: Ar I](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable5.htm)
(`spectroscopy.csv`; p. ej. 2p9→1s5 = 811,754 nm en vacío). `S_high`, `T_high`, `S_v0`, `T_v0` son
los excímeros singlete/triplete vibracionalmente calientes/relajados (primer/segundo continuo); no
hay perfiles tabulados, así que su forma es solo de visualización (`[shapes]` del `model.toml`).
Las emisiones de `hl` no tienen λ única.

## Validación

[argon_cascade_1bar_300K_1mm.xlsx](argon_cascade_1bar_300K_1mm.xlsx) contiene la red de Stankov a
1 bar, 300 K, 1 mm: los tests comparan tasas, generador, probabilidades de transición, salidas
terminales y fotones con este Excel (`tests/test_network.py`). El Excel define `P(ground, ground)=1`
para cerrar la cadena absorbente; su hoja `Expected photons` cuenta solo fotones de niveles
superiores.
