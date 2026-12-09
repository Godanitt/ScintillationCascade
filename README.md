# ScintillationCascade

Centelleo de mezclas de gases nobles a partir de las **excitaciones iniciales** (Garfield++ o
Degrad) y de un **modelo de cascada** (red lineal de reacciones: colisiones, transferencias,
emisiones radiativas). Para cada fichero de entrada devuelve un ROOT con el **espectro** y los
**fotones por electrón** (secundario, avalancha) o **por MeV** (primario) de cada canal.

Ahora mismo: Ar/CF$_4$, modelo `ArCF4/v1`. El modelo cinético (ajustado) vive en el repositorio
hermano [ScintillationKinetic](https://github.com/Godanitt/ScintillationKinetic); aquí solo se
leen sus salidas para compararlas.

## Uso rápido

```bash
python3 -m venv .venv                                  # Python >= 3.11
.venv/bin/python -m pip install -r requirements.txt

.venv/bin/python run.py predict mi_fichero.root      # Garfield (hLevels) -> secundario
.venv/bin/python run.py predict mi_degrad.txt        # Degrad -> primario
.venv/bin/python run.py predict                      # todo data/ArCF4/ (secundario y primario)
.venv/bin/python run.py figures                      # rendimiento vs % CF4 y espectros
.venv/bin/python run.py compare experimental         # datos medidos vs predicción
.venv/bin/python run.py compare kinetic              # cascada vs modelo cinético
.venv/bin/python run.py all                          # todo lo anterior
.venv/bin/python run.py models                       # modelos disponibles
```

Opciones comunes: `--model ArCF4/v1` (por defecto) y `--output CARPETA`.

`predict` imprime, por fichero, el total y los rendimientos por ventana, y escribe el ROOT:

```
ar_95.0_cf4_5.0_56.8kVcm_1.000bar_0.0500mm_100npe.root: 2.505 photons/electron
  [VUV_100-200nm 1.822  UV_200-400nm 0.05524  VIS_400-800nm 0.3519  NIR_800-1200nm 0.02653  IR_lines 0.03762]
  -> output/predictions/ArCF4/v1/secondary/gem_1bar/ar_95.0_cf4_5.0_56.8kVcm_1.000bar_0.0500mm_100npe.root
```

Desde Python:

```python
from cascade import predict, rootio

p = predict("mi_fichero.root")            # o .txt de Degrad; model="ArCF4/v1"
p.channels()                              # fotones/electrón por canal (y por origen)
p.windows()                               # fotones/electrón por ventana de longitud de onda
p.lines                                   # cada emisión: canal, λ, rendimiento
p.spectrum(edges)                         # fotones por bin; p.density(grid) = dN/dλ
rootio.write(p, "salida.root")
```

## Meter un ROOT nuevo (plug and play)

Cualquier fichero de Garfield++ con `hLevels`, `dataOfGas` (o `gasData`) y
`dataPerPrimaryElectron` funciona tal cual: `run.py predict fichero.root`. La composición, la
presión (bar, o Torr si no hay `pressureBar`), la temperatura, el gap y el número de electrones de
avalancha se leen del propio fichero. Si está dentro de `data/ArCF4/` la salida reproduce su ruta en
`output/predictions/ArCF4/v1/`; si no, va a `output/predictions/ArCF4/v1/custom/`.

Para que entre en las figuras, ponlo en una serie `data/ArCF4/secondary/<detector>_<presión>/`
(p. ej. `gem_1bar`, `thgem_50mbar`). Un Degrad `.txt` en `data/ArCF4/primary/` entra en las
figuras de primario.

Los niveles del histograma se identifican con los catálogos `data/levels/<Gas>_level_data.csv`
(índice de `GetLevel`, bloques por gas en el orden de `SetComposition`; se comprueba que el número de
bins coincide). Para un gas nuevo hay que exportar su catálogo con
[obtain_levels.cxx](data/levels/obtain_levels.cxx) con la misma versión de Garfield/Magboltz.

## Salida ROOT

| Objeto | Contenido |
|---|---|
| `hSpectrum` (TH1D) | fotones por unidad (e⁻ o MeV) en bins de 1 nm, 100–1200 nm |
| `hChannels` (TH1D) | un bin con etiqueta por canal: fotones por unidad |
| `channels` (TTree) | `name`, `label`, `yield` y `yield_<origen>` (p. ej. `yield_Ar`, `yield_CF4_dissociation`) |
| `windows` (TTree) | `name`, `label`, `min_nm`, `max_nm`, `yield`, `yield_<origen>` |
| `lines` (TTree) | una entrada por emisión: reacción, estados, banda, canal, λ, anchura, rendimientos |
| `populations` (TTree) | `origin`, `state`, `count` (en unidades de la entrada), `per_unit` |
| `meta` (TTree) | modelo, fichero, tipo, unidad, gases, presión, T, gap, primarios, electrones, energía |
| `README` (TObjString) | esta descripción |

Normalización: secundario = fotones por electrón de avalancha (n_e = ganancia × primarios,
`neTotal` o suma de `nElectrons`); primario = fotones por MeV depositado (Degrad da colisiones por
evento primario). Cada carpeta lleva un `summary.csv` con una fila por fichero. El mismo formato lo
escribe ScintillationKinetic.

Los rendimientos son la **esperanza exacta** de la cascada (sin ruido Monte Carlo). Las formas del
espectro (gaussianas) solo reparten los fotones en λ; nunca cambian los rendimientos. Las emisiones
del nivel agrupado `Ar_hl` no tienen λ única: cuentan en su canal pero no en el espectro ni en las
ventanas.

## Estructura

```
run.py                       interfaz de línea de comandos
cascade/                     librería
  readers/                   Garfield (.root) y Degrad (.txt) -> niveles + condiciones
  levels.py                  niveles -> estados iniciales (reglas del modelo)
  reactions.py, network.py   tablas de reacciones, tasas y esperanzas exactas
  model.py                   carga models/<mezcla>/<versión>/model.toml
  prediction.py              Prediction, predict(), interpolación en concentración
  rootio.py                  formato ROOT de salida
  pipeline.py, figures.py    lotes, summary.csv y figuras
  compare.py                 comparaciones experimental y cinética
  montecarlo.py              simulación evento a evento (tiempos; comprobación de las esperanzas)
models/
  Ar/stankov2022/            Ar puro (Stankov 2022): base de las mezclas con Ar
  ArCF4/v1/                  modelo Ar/CF4 actual
data/
  levels/                    catálogos de niveles de Garfield
  ArCF4/secondary/<serie>/   Garfield por detector y presión (gem_1bar, thgem_50mbar, ...)
  ArCF4/secondary/comparations/  Garfield en las condiciones de los experimentos
  ArCF4/primary/             Degrad
  ArN2/primary/              Degrad Ar/N2 (para un futuro modelo ArN2)
  experimental/              rendimientos medidos + ArCF4.toml (cómo compararlos)
output/
  predictions/ArCF4/v1/      ROOT por fichero, summary.csv y figures/
  comparations/experimental/ArCF4/v1/
  comparations/kinetic/ArCF4/v1/
tests/
```

## Modelos

Un modelo es una carpeta `models/<mezcla>/<versión>/` con un `model.toml` (qué tablas de reacciones
usa, cómo se asignan los niveles de entrada a estados iniciales, qué canales y ventanas se reportan
y qué formas tiene el espectro). Ver [models/README.md](models/README.md) para crear `ArCF4/v2` o
`ArN2/v1`. El modelo actual está descrito en [models/ArCF4/v1/README.md](models/ArCF4/v1/README.md).

## Comparaciones

- `compare experimental`: puntos de Fraga y Brunbauer (visible 400–800 nm, UV 200–400 nm, líneas IR
  del Ar) frente a la predicción con los Garfield de `data/ArCF4/secondary/comparations/`. Los
  datasets, condiciones y el factor de escala de Brunbauer están en
  [data/experimental/ArCF4.toml](data/experimental/ArCF4.toml).
- `compare kinetic`: lee los ROOT de `../ScintillationKinetic/output/predictions/ArCF4/v1/secondary/`
  (genéralos allí con `python run.py predict --model ArCF4/v1`; otra versión con
  `--kinetic-model ArCF4/v2`, otra carpeta con `--kinetic CARPETA`) y los compara con la
  cascada para los mismos ficheros: rendimientos UV/visible/IR y espectros 200–800 nm.

## Tests

```bash
.venv/bin/python -m unittest discover -s tests
```

Comprueban tasas y unidades, la red de Stankov frente al
[Excel de referencia](models/Ar/stankov2022/argon_cascade_1bar_300K_1mm.xlsx), la ramificación de
los niveles J=1 (Ballou), el mapeo de niveles de Garfield y Degrad, la Monte Carlo frente a las
esperanzas exactas, la interpolación, la validación de `model.toml` (cada emisión en exactamente un
canal) y el formato ROOT.
