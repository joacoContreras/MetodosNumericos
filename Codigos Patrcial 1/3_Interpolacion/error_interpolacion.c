/* ============================================================================
 * FUNCION DE ERROR DE INTERPOLACION
 *
 * Proposito: NO calcula el polinomio "a mano" con Lagrange o Vandermonde
 * paso a paso -- en el Python original se usa el atajo built-in de NumPy
 * (polyfit/poly1d) para obtener directamente el polinomio interpolador, y
 * el foco esta en ANALIZAR el error |P(x) - f(x)| a lo largo de todo el
 * intervalo, no solo en los nodos.
 *
 * Util para: el ejercicio tipico de "comparar P(x) con f(x) y ver
 * donde se cruzan/separan" -- confirma que la interpolacion es exacta en
 * los nodos, pero se degrada (el error crece) en los tramos intermedios,
 * sobre todo donde los nodos estan mas espaciados entre si.
 *
 * ADAPTACION NECESARIA: C estandar no tiene un equivalente de np.polyfit.
 * Como el grado usado es (cantidad de puntos - 1) -- es decir, se pide una
 * INTERPOLACION EXACTA, no una regresion -- el mismo polinomio unico se
 * puede obtener con la formula de Lagrange (igual que en
 * interpolacion_lagrange.c de este mismo proyecto), que da identicamente
 * el mismo resultado que polyfit/poly1d para este caso.
 *
 * Se imprime una tabla de puntos muestreados con el error |P(x)-f(x)|.
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

#define N 5   /* cantidad de nodos (x_datos/y_datos) */

/* Funcion real que genero los datos (si la conoces). Si no la tenes, esta
 * funcion no se usa para nada mas que calcular el error contra P(x); el
 * resto del codigo (polinomio interpolador + muestreo) sigue funcionando
 * igual. */
double f(double x) {
    return log(x * x + 1) - sin(x);
}

void multiplicar_binomio(double poly[N], int grado, double raiz, double resultado[N]) {
    int i;
    for (i = 0; i <= grado + 1; i++) resultado[i] = 0.0;
    for (i = 0; i <= grado; i++) {
        resultado[i]     += -raiz * poly[i];
        resultado[i + 1] += poly[i];
    }
}

double evaluar_polinomio(double coef[N], int n, double x_val) {
    int i;
    double suma = 0.0;
    for (i = 0; i < n; i++) suma += coef[i] * pow(x_val, i);
    return suma;
}

int main(void) {
    /* Datos de la tabla (nodos) */
    double x_datos[N] = {1.0, 1.2, 1.5, 1.75, 2.0};
    double y_datos[N] = {-0.148, -0.040, 0.181, 0.419, 0.700};
    int n = N;
    int i, j;

    /* PROCEDIMIENTO */
    /* grado = n - 1: grado justo para interpolacion exacta (no regresion) */
    double P[N] = {0};   /* coeficientes del polinomio interpolador, grado n-1 */

    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            if (x_datos[i] == x_datos[j]) {
                printf("[X] Hay nodos x repetidos. La interpolacion requiere todos los x distintos.\n");
                return 1;
            }
        }
    }

    /* Polinomio interpolador (grado n-1 -> pasa EXACTO por todos los nodos),
     * calculado con la formula de Lagrange (equivalente a np.polyfit aca). */
    for (i = 0; i < n; i++) {
        double Li[N], tmp[N];
        int grado = 0;
        double denominador = 1.0;

        Li[0] = 1.0;
        for (j = 0; j < n; j++) {
            if (j != i) {
                multiplicar_binomio(Li, grado, x_datos[j], tmp);
                grado++;
                { int k; for (k = 0; k <= grado; k++) Li[k] = tmp[k]; }
                denominador *= (x_datos[i] - x_datos[j]);
            }
        }
        for (j = 0; j <= grado; j++) {
            P[j] += (Li[j] / denominador) * y_datos[i];
        }
    }

    /* Verificacion: P(xi) debe coincidir con y_datos en todos los nodos */
    printf("Verificacion P(xi) == yi (interpolacion exacta):\n");
    for (i = 0; i < n; i++) {
        double p_val = evaluar_polinomio(P, n, x_datos[i]);
        printf("  P(%g) = %.6f   y_dato = %g   diferencia = %.2e\n",
               x_datos[i], p_val, y_datos[i], fabs(p_val - y_datos[i]));
    }

    /* Rango para evaluar el error en todo el intervalo, no solo en los nodos */
    {
        int muestras = 200;
        double a = x_datos[0], b = x_datos[0];
        double x_val, p_val, f_val, error, error_max;
        double x_max = 0.0;
        int idx;

        for (i = 1; i < n; i++) {
            if (x_datos[i] < a) a = x_datos[i];
            if (x_datos[i] > b) b = x_datos[i];
        }

        error_max = -1.0;
        for (idx = 0; idx < muestras; idx++) {
            x_val = a + (b - a) * idx / (muestras - 1);
            p_val = evaluar_polinomio(P, n, x_val);
            f_val = f(x_val);
            error = fabs(p_val - f_val);
            if (error > error_max) {
                error_max = error;
                x_max = x_val;
            }
        }

        printf("\nError maximo en el intervalo: %.6f  en x = %.4f\n", error_max, x_max);
        printf("(en los nodos el error es chico pero no nulo si los y_datos estan redondeados; entre nodos puede crecer)\n");

        /* SALIDA - tabla de puntos muestreados */
        printf("\nTabla de error |P(x) - f(x)| muestreado en [%.4f, %.4f]:\n", a, b);
        {
            int muestras_tabla = 11;
            for (idx = 0; idx < muestras_tabla; idx++) {
                x_val = a + (b - a) * idx / (muestras_tabla - 1);
                p_val = evaluar_polinomio(P, n, x_val);
                f_val = f(x_val);
                printf("  x = %8.4f  ->  error = %10.6f\n", x_val, fabs(p_val - f_val));
            }
        }
    }

    return 0;
}
