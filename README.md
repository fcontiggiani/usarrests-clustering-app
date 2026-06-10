# Analisis interactivo de clusters con USArrests

Aplicacion interactiva desarrollada en **R/Shiny** para explorar un ejercicio de analisis de clusters usando la base de datos incorporada `datasets::USArrests`.

`USArrests` contiene observaciones para los 50 estados de Estados Unidos y cuatro variables numericas: `Murder`, `Assault`, `UrbanPop` y `Rape`. El objetivo de la app es permitir una exploracion guiada de las decisiones habituales en clustering: estandarizacion de variables, matriz de covarianzas, matriz de correlaciones, eleccion de distancias, seleccion del numero de clusters y comparacion entre K-Means y clustering jerarquico aglomerativo.

## Funcionalidades

- Carga automatica de `datasets::USArrests`.
- Opcion para trabajar con variables originales o variables estandarizadas mediante z-score.
- Calculo y visualizacion de:
  - matriz de covarianzas;
  - matriz de correlaciones;
  - heatmap de correlaciones.
- Medidas de distancia disponibles:
  - Euclidea;
  - Manhattan;
  - Pearson: `1 - correlacion de Pearson`;
  - Eisen: `sqrt(2 * (1 - correlacion de Pearson))`;
  - Spearman: `1 - correlacion de Spearman`;
  - Kendall: `1 - correlacion de Kendall`.
- Evaluacion del numero optimo de clusters con:
  - metodo del codo / WSS;
  - silueta promedio;
  - gap statistic.
- Aplicacion de dos estrategias de clustering:
  - K-Means con numero libre de clusters;
  - metodo jerarquico aglomerativo con distintos enlaces.
- Visualizacion de:
  - dendograma con colores por grupo;
  - espacio de observaciones proyectado por PCA;
  - regiones aproximadas de clusters en el plano PCA;
  - tabla de asignacion de estados a clusters.

## Estructura del repositorio

```text
usarrests-clustering-app/
├── app.R
├── README.md
├── DESCRIPTION
├── .gitignore
└── LICENSE
```

## Requisitos

Instalar R y los paquetes necesarios:

```r
install.packages(c("shiny", "ggplot2", "cluster"))
```

## Uso local

Desde R o RStudio, ejecutar:

```r
shiny::runApp(".")
```

Tambien se puede abrir el archivo `app.R` en RStudio y presionar **Run App**.

## Guia de uso de la app

1. Elegir si se desea estandarizar las variables.
   - La estandarizacion es recomendable porque las variables de `USArrests` tienen escalas diferentes.
   - Si se desactiva, las variables con mayor escala pueden dominar las distancias.

2. Revisar la matriz de covarianzas y la matriz de correlaciones.
   - La covarianza muestra asociacion en unidades originales o estandarizadas.
   - La correlacion muestra asociacion lineal normalizada entre variables.

3. Observar el heatmap de correlaciones.
   - Permite detectar rapidamente relaciones positivas o negativas entre variables.

4. Seleccionar una medida de distancia.
   - Las distancias Euclidea y Manhattan trabajan directamente con valores de las variables.
   - Las distancias Pearson, Spearman, Kendall y Eisen se basan en similitud de perfiles entre observaciones.

5. Evaluar el numero de clusters.
   - Comparar el metodo del codo, la silueta promedio y el gap statistic.
   - No siempre los metodos coinciden; conviene interpretar los resultados junto con el dendograma y el grafico PCA.

6. Elegir el metodo de clustering.
   - **K-Means**: particiona las observaciones minimizando variabilidad interna. Usa distancia euclidea de forma implicita.
   - **Jerarquico aglomerativo**: construye una jerarquia de agrupamientos a partir de la distancia seleccionada.

7. Definir el numero de clusters.
   - Se puede usar el numero sugerido por los metodos de evaluacion o probar valores manualmente.

8. Interpretar el dendograma y el plano PCA.
   - El dendograma ayuda a ver fusiones sucesivas entre observaciones.
   - El plano PCA resume el espacio multivariado en dos dimensiones.
   - Las regiones coloreadas son una aproximacion visual por cercania al centroide de cada cluster en el plano PCA.


## Subir a GitHub

Crear un repositorio nuevo y ejecutar desde la terminal:

```bash
git init
git add .
git commit -m "Agregar app Shiny de clustering con USArrests"
git branch -M main
git remote add origin https://github.com/USUARIO/NOMBRE-DEL-REPOSITORIO.git
git push -u origin main
```

Reemplazar `USUARIO` y `NOMBRE-DEL-REPOSITORIO` por los datos del repositorio creado.

## Notas metodologicas

- La decision de estandarizar modifica fuertemente los resultados cuando las variables tienen escalas distintas.
- K-Means no usa la distancia seleccionada en el panel, porque su formulacion clasica optimiza distancia euclidea respecto de centroides.
- En el clustering jerarquico, la distancia seleccionada impacta directamente en el dendograma y en los grupos obtenidos.
- Las regiones del grafico PCA son una representacion bidimensional aproximada; la asignacion real de clusters se calcula en el espacio de variables completo.

# Campo "Enlace jerárquico"

El campo **"Enlace jerárquico"** define cómo se calcula la distancia entre grupos de observaciones cuando se selecciona el método **jerárquico aglomerativo**.

En el clustering jerárquico, al inicio cada estado de `USArrests` funciona como un cluster individual. Luego, el algoritmo fusiona progresivamente los clusters más parecidos. El criterio de enlace responde a la pregunta: **“¿cómo mido qué tan lejos está un cluster de otro?”**.

Este campo afecta principalmente:

- la forma del dendrograma;
- el orden de las fusiones entre estados o grupos de estados;
- la asignación final de clusters al cortar el dendrograma en un número determinado de grupos.

Opciones disponibles en la app:

| Enlace | Interpretación |
|---|---|
| `complete` | Calcula la distancia entre dos clusters usando los puntos más alejados entre sí. Tiende a formar clusters compactos. |
| `single` | Usa los puntos más cercanos entre dos clusters. Puede generar cadenas largas de observaciones. |
| `average` | Usa la distancia promedio entre todos los pares de puntos de ambos clusters. Es una opción balanceada. |
| `ward.D2` | Une clusters buscando minimizar el aumento de varianza interna. Suele producir clusters homogéneos y bien separados. Es especialmente recomendable con distancia euclídea. |
| `centroid` | Calcula la distancia entre los centroides de los clusters. |
| `mcquitty` | Usa un promedio ponderado simple entre distancias de clusters. |

Para este ejercicio, una configuración inicial recomendable es **`ward.D2` con distancia euclídea**. Luego conviene comparar contra **`average`** o **`complete`** para evaluar si cambia la estructura de grupos.

## Licencia

Este proyecto se distribuye bajo licencia MIT.
