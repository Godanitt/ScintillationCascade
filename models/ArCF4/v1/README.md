# ArCF4/v1 — cascada Ar/CF₄

`reactions.csv` = filas de [Ar/stankov2022](../../Ar/stankov2022/README.md) sin cambios + bloque
CF₄ generado por [build_reactions.py](build_reactions.py):

- **Ar altamente excitado.** `hl` (niveles agrupados por encima de 2p1) decae colisionalmente a
  **2p1** (fila 289 de Stankov). Ar** = 2p10…2p1 y `hl`.
- **Quenching de Ar\*\*** (m³/s): CF₄ 1,80·10⁻¹⁶, N₂ 1,58·10⁻¹⁶, CH₄ 6,53·10⁻¹⁶, CO₂ 6,33·10⁻¹⁶.
  Los niveles J=1 resueltos (3d5, 2s4, 3d2, 2s2, 3s1′) no tienen quenching.
- **Transferencia a CF₃.** Todos los 2p (12,907–13,480 eV) + CF₄ → CF₃\*(2A₂″) (resonante);
  `hl` + CF₄ → CF₃\*\* (mismo depósito que la disociación neutra de CF₄ por impacto electrónico
  ≥ 12,9 eV, que entra como población inicial de `CF3_hi`).
- **CF₃.** CF₃\*\* → CF₃\*(2A₂″) 9 %, resto no emisor. CF₃\*(2A₂″) radiativo 100 %: 630 nm (85 %) y
  260 nm (15 %). Los A del CF₃ son marcadores: solo importa la ramificación para los rendimientos.

Poblaciones iniciales (`[[populations]]` en `model.toml`): las excitaciones de Ar por la regla
`argon`, y `CF3_hi` desde los niveles CF₄ `NEUTRAL DISS` ≥ 12,9 eV. Las columnas `yield_Ar` y
`yield_CF4_dissociation` de la salida separan los fotones según de dónde arrancó la cascada.

Canales de salida: `CF3_630nm`, `CF3_260nm`, `Ar_2p_1s` (líneas IR 667–1149 nm), `Ar_J1_2p`
(1047–2099 nm), `Ar_resonance` (104,8/106,7 nm), `Ar2_first_continuum`, `Ar2_second_continuum` y
`Ar_hl` (sin λ única). Ventanas: `VUV_100-200nm`, `UV_200-400nm`, `VIS_400-800nm`,
`NIR_800-1200nm` e `IR_lines` (líneas a 696/727/750/763/772 ± 4 nm).

Formas del espectro (solo visualización): líneas del Ar G(σ = 2,5 nm), CF₃ 630 nm G(σ = 40 nm),
CF₃ 260 nm G(σ = 25 nm), continuos del Ar₂\* a 110 y 128 nm con FWHM 10 nm.

Gap: los Garfield dan el suyo; Degrad no tiene, se usa 1 mm (solo entra en las tasas de escape
efectivo de las líneas de resonancia y de `hl`).

Limitaciones: las líneas de resonancia usan una tasa de escape efectiva y no se transportan;
la emisión de CF₄⁺ y del tercer continuo del Ar no está en esta cascada (sí en el modelo cinético).
