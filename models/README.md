# Modelos de cascada

Cada modelo es una carpeta `models/<mezcla>/<versión>/` y se selecciona con
`--model <mezcla>/<versión>` (por defecto `ArCF4/v1`):

```
models/ArCF4/v1/
  model.toml            configuración (lo único que lee el código)
  reactions.csv         reacciones (generado por build_reactions.py)
  spectroscopy.csv      energías de nivel (cm⁻¹, vacío) para las longitudes de onda Ritz
  build_reactions.py    construye reactions.csv a partir de models/Ar/stankov2022 + bloque CF4
  README.md             física y referencias del modelo
```

## Nueva versión (p. ej. `ArCF4/v2`)

1. `cp -r models/ArCF4/v1 models/ArCF4/v2` y cambia `name = "ArCF4/v2"` en `model.toml`.
2. Cambia la física:
   - constantes de `build_reactions.py` (coeficientes de quenching, estados con transferencia
     directa, ramificaciones del CF₃) y `python models/ArCF4/v2/build_reactions.py`, o
   - directamente filas de `reactions.csv`.
3. `python run.py all --model ArCF4/v2`. Las salidas van a `output/predictions/ArCF4/v2/` y
   `output/comparations/*/ArCF4/v2/`, sin tocar las de v1.

Si una emisión nueva no cae en ningún canal (o en dos), el modelo no carga y el error dice qué
reacción es: añade o ajusta un `[channels.X]`.

## Nueva mezcla (p. ej. `ArN2/v1`)

Crea `models/ArN2/v1/model.toml` con sus reacciones, y pon las entradas en `data/ArN2/primary/`
(Degrad) o `data/ArN2/secondary/<detector>_<presión>/` (Garfield). Si hace falta un gas nuevo en
Garfield, su catálogo `data/levels/<Gas>_level_data.csv`.

## `reactions.csv`

Columnas obligatorias: `id, initial, final, process, coefficient, unit, rate_law, photon, reference`;
opcionales `wavelength_nm` (vacío) y `band`.

- Estados: sin prefijo son de Ar (`1s5`, `2p10`, `hl`, `S_high`); otras especies llevan prefijo
  (`CF3_hi`, `N2_C`). Productos separados por ` + ` y multiplicidades `2*estado`.
- Leyes: `A` (s⁻¹), `C/sqrt(d_m)` (escape efectivo, √m/s, usa el gap), `k*n_X`, `k*n_X**2`,
  `k*n_X*n_Y` (m³/s, m⁶/s, cm³/s, cm⁶/s). Densidades de gas ideal a la presión y T de la entrada.
- `photon = 1`: la reacción emite un fotón. Su λ es `wavelength_nm`, o la λ Ritz de
  `spectroscopy.csv` si es una transición entre dos niveles tabulados; si no, queda como banda
  (`band`) sin λ (p. ej. `unresolved_Ar_hl`).
- Se rechazan redes sin cascada finita (radio espectral de la matriz de descendencia ≥ 1).

## `model.toml`

```toml
name = "ArCF4/v1"
description = "..."
reactions = ["reactions.csv"]          # una o varias tablas (se concatenan; ids únicos)
spectroscopy = "spectroscopy.csv"

[mixture]
base = "Ar"                            # gas base y aditivo: eje x de las figuras (% aditivo)
additive = "CF4"

[defaults]                             # solo si la entrada no lo da (Degrad no tiene gap)
gap_mm = 1.0
temperature_K = 293.15

[[populations]]                        # niveles de entrada -> estados iniciales (gana la primera)
name = "Ar"                            # origen: columnas yield_Ar
gas = "Ar"
rule = "argon"                         # mapeo de Paschen incorporado (1s, 2p, J=1 resueltos, hl)

[[populations]]
name = "CF4_dissociation"
gas = "CF4"
contains = "NEUTRAL DISS"              # texto del nivel (Garfield/Degrad), sin importar espacios
min_eV = 12.9                          # intervalo [min_eV, max_eV)
state = "CF3_hi"

[channels.CF3_630nm]                   # cada emisión en exactamente un canal
label = "CF3*(2A2'') -> 1A2'' (630 nm band)"
bands = ["CF3_630nm"]                  # selectores (AND): bands, sources (patrones *), min_nm, max_nm

[windows."VIS_400-800nm"]              # rendimiento integrado por λ (centro), límites incluidos
min_nm = 400
max_nm = 800

[windows.IR_lines]                     # o una lista de líneas con tolerancia
bands = ["atomic_line"]
lines_nm = [696, 727, 750, 763, 772]
tolerance_nm = 4

[shapes]                               # formas del espectro (gaussianas de área 1)
atomic_line = { sigma_nm = 2.5 }
singlet_second_continuum = { centre_nm = 128.0, fwhm_nm = 10.0 }

[figures]                              # qué se dibuja en las figuras de rendimiento
window = "VIS_400-800nm"
additive_channel = "CF3_630nm"
direct_origin = "CF4_dissociation"
```

Los nombres de las ventanas `UV_200-400nm`, `VIS_400-800nm` e `IR_lines` son los que usan las
comparaciones experimental y cinética: mantenlos en los modelos Ar/CF₄.
