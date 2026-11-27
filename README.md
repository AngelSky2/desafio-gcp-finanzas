# Gradientes Conjugados Precondicionado (GCP) aplicado a una cartera de inversiones

Desafío académico de **Métodos Numéricos**, UMSA, Carrera de Informática.
Estudiante: **Alejandro Angel Cruz Chacón** · Mención: **Desarrollo e Innovación** · Modalidad: individual · Área: Finanzas.

**Página web:** https://angelsky2.github.io/desafio-gcp-finanzas/

La página aplica el algoritmo GCP de Suñagua (2020) a la **cartera óptima media-varianza (Markowitz/Merton)**
con 5 activos. Analiza tres escenarios (ideal, bajo estrés financiero y mal condicionado) y los compara con
Cholesky/LU, que sirven de solución de referencia, y con GC sin precondicionar.

## Modelo

Un inversionista maximiza `U(x) = (μ − r_f)ᵀx − (γ/2) xᵀΣx`. La condición de primer orden da el sistema

```
γ Σ x = μ − r_f      ⇔      A x = b,   A = γΣ (simétrica y definida positiva),   b = μ − r_f
```

| Variable | Significado (fracción del capital) |
|---|---|
| x₁ | Bonos del TGN |
| x₂ | Bonos corporativos (BBV) |
| x₃ | Acciones |
| x₄ | Fondo de inversión inmobiliario |
| x₅ | Oro / ETF internacional |
| 1 − Σxᵢ | DPF (activo libre de riesgo) |

`a_ij = γ ρ_ij σ_i σ_j` mide el costo marginal de riesgo y `b_i` es la prima de riesgo del activo i.
Los parámetros son **ilustrativos**: están calibrados con órdenes de magnitud típicos (ASFI, BBV, BCB) y no son cotizaciones reales.

| Escenario | Qué cambia | κ(A) | κ(M⁻¹A) Jacobi | Iter. GC | Iter. GCP |
|---|---|---|---|---|---|
| Ideal | volatilidades similares, correlaciones bajas | 5.63 | 2.39 | 5 | 5 |
| Bajo estrés | r_f ↑ 3.5→5.5 %, σ ×1.5–1.8, correlaciones ↑ (contagio) | 13.3 | 6.40 | 5 | 5 |
| Mal condicionado | σ₁ = 0.2 % (mal escalamiento) y ρ₃₄ = 0.998 (interdependencia) | 1.58·10⁵ | 3.48·10³ | 6 | 5 |

## Funcionalidades (secciones de la página)

1. Inicio · 2. Caso de estudio · 3. Formulación, con la prueba de simetría y SPD (Sylvester y autovalores) para cada escenario
4. Entrada de datos: editor de A, b y x₀, n entre 4 y 10, tolerancia, Nmáx, precondicionador (Jacobi, SSOR, IC(0) o ninguno) y recálculo automático
5. Tres escenarios, cada uno con botón de carga · 6. Solución de referencia (Cholesky, verificada con LU)
7. GCP vs GC: vectores, iteraciones, residuos, gráfico de convergencia y traza αₖ/βₖ
8. Errores Ea, Er y Ep por variable, residuo global, κ₂(A), κ₁(A) y κ(M⁻¹A) · ★ Tabla comparativa obligatoria
9. **Aporte de la mención (Desarrollo e Innovación, énfasis de Desarrollo de Sistemas):** arquitectura en capas, componentes, tabla de validaciones matemáticas de entrada, importación/exportación (JSON/CSV) y prueba de escalabilidad con n de hasta 200 (GC: 3237 iteraciones; GCP-Jacobi: 45)
   - 9.5 Innovación: estimación de A desde datos simulados, correlaciones y sensibilidad
10. Módulo QA: las pruebas se ejecutan en vivo en el navegador · 11. Conclusiones y referencias

## Arquitectura

Sitio estático en HTML, CSS y JavaScript (ES modules). No usa dependencias ni requiere compilación.

```
index.html            estructura de las 11 secciones
css/styles.css        estilos (tema claro/oscuro)
js/config.js          datos del estudiante (EDITAR)
js/linalg.js          álgebra lineal: Cholesky, LU, sustituciones, det, menores, autovalores (Jacobi), κ
js/solvers.js         GC/GCP (Suñagua 2020) y precondicionadores Jacobi, SSOR e IC(0); κ(M⁻¹A)
js/scenarios.js       activos, parámetros y justificación de los 3 escenarios; construcción de A y b
js/analysis.js        validación de entrada (no lanza excepciones), pipeline completo y sensibilidad
js/datasci.js         PRNG, simulación de rendimientos, estadística descriptiva, covarianza muestral
js/charts.js          gráficos SVG (convergencia, barras, mapa de calor)
js/qa.js              casos de prueba: Entrada / Esperado / Obtenido / Conclusión
js/app.js             controlador de la interfaz: estado → análisis → render
js/devtools.js        importar/exportar JSON/CSV, prueba de escalabilidad (matrices SPD aleatorias)
tests/run-tests.mjs   ejecuta los casos QA en Node
```

Los módulos numéricos no tocan el DOM, así que el navegador y Node ejecutan el mismo código.

## Ejecución local

```bash
git clone https://github.com/AngelSky2/desafio-gcp-finanzas.git
cd desafio-gcp-finanzas
python3 -m http.server 8080     # o: npm start
# abrir http://localhost:8080
npm test                        # pruebas en Node (requiere Node ≥ 18)
```

(Los ES modules no cargan con `file://`; hace falta un servidor local.)

## Pruebas (QA)

| ID | Prueba |
|---|---|
| T1 | Carga de cada escenario: converge con ‖r‖/‖b‖ < 1e-6 y coincide con Cholesky |
| T2 | Matriz no simétrica, matriz no definida positiva, celdas vacías y n < 4: se detectan sin colapsar |
| T3 | Edición dinámica: se escribe en una celda de la interfaz y se verifica el recálculo (solo navegador) |
| T4 | Precondicionamiento: iter(GCP) ≤ iter(GC) y κ(M⁻¹A) < κ(A) en el escenario mal condicionado |
| T5–T7 | Cholesky vs LU, todos los precondicionadores, caso borde b = 0 |

## Referencias

- Suñagua S., P. (2020). Método de Gradientes Conjugados Precondicionado. *Revista Boliviana de Matemática – UMSA*, 04, 2–7.
- Golub, G. H., & Van Loan, C. F. (2013). *Matrix Computations* (4th ed.). JHU Press.
- Saad, Y. (2003). *Iterative Methods for Sparse Linear Systems* (2nd ed.). SIAM.
- Markowitz, H. (1952). Portfolio Selection. *Journal of Finance*, 7(1), 77–91.
