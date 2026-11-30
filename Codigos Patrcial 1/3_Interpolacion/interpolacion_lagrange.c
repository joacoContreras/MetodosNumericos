/* ============================================================================
 * INTERPOLACION DE LAGRANGE
 *
 * Construye el polinomio interpolador que pasa exactamente por los n nodos
 * (xi, yi) usando la formula de Lagrange:
 *   P(x) = sum_i  yi * L_i(x)      donde  L_i(x) = prod_{j!=i} (x-xj)/(xi-xj)
 *
 * Version en C equivalente a Interpolacion_Lagrange.py.
 *
 * ADAPTACION NECESARIA: el original usa sympy (algebra simbolica) para
 * expandir el polinomio y mostrarlo con fracciones exactas. C estandar no
 * tiene algebra simbolica, asi que:
 *  - Los coeficientes se calculan en punto flotante multiplicando los
 *    binomios (x - xj) termino a termino (convolucion de polinomios),
 *    igual a la version DECIMAL que ya mostraba el script de Python
 *    (sym.N(polisimple, 6)).
 *  - Se imprime una tabla de puntos muestreados de P(x) en el intervalo
 *    [min(xi), max(xi)].
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

#define N 5   /* cantidad de nodos */

/* Multiplica poly(x) (grado 'grado', grado+1 coeficientes, indice = potencia
 * de x) por el binomio (x - raiz). Resultado (grado 'grado'+1) en 'resultado'. */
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

void mostrar_polinomio(double coef[N], int n) {
    int i, primero = 1;
    for (i = n - 1; i >= 0; i--) {
        double c = coef[i];
        if (fabs(c) < 1e-12) continue;
        if (!primero) printf(c < 0 ? " - " : " + ");
        else if (c < 0) printf("-");
        primero = 0;
        if (i == 0) printf("%.4f", fabs(c));
        else if (i == 1) printf("%.4f*x", fabs(c));
        else printf("%.4f*x^%d", fabs(c), i);
    }
    printf("\n");
}

int main(void) {
    /* INGRESO */
    double xi[N] = {1, 3, 5, 7, 13};
    double yi[N] = {800, 2310, 3090, 3940, 4755};
    double x_hat = 6.0;
    int hay_x_hat = 1;
    int n = N;
    int i, j;
    double polinomio[N] = {0};   /* coeficientes acumulados del polinomio interpolador */

    /* PROCEDIMIENTO */
    /* Chequeo de nodos xi distintos (mismo requisito que en Python) */
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            if (xi[i] == xi[j]) {
                printf("[X] Hay nodos xi repetidos.\n");
                return 1;
            }
        }
    }

    for (i = 0; i < n; i++) {
        double Li[N], tmp[N];
        int grado;
        double denominador;

        Li[0] = 1.0;
        grado = 0;
        denominador = 1.0;

        for (j = 0; j < n; j++) {
            if (j != i) {
                multiplicar_binomio(Li, grado, xi[j], tmp);
                grado++;
                { int k; for (k = 0; k <= grado; k++) Li[k] = tmp[k]; }
                denominador *= (xi[i] - xi[j]);
            }
        }

        /* Li(x) = numerador / denominador; acumula yi[i]*Li(x) en polinomio */
        for (j = 0; j <= grado; j++) {
            polinomio[j] += (Li[j] / denominador) * yi[i];
        }
    }

    /* SALIDA - texto */
    printf("======================================================================\n");
    printf("DATOS DE ENTRADA\n");
    printf("======================================================================\n");
    for (i = 0; i < n; i++) {
        printf("  Nodo %d: (x%d, y%d) = (%.4f, %.4f)\n", i, i, i, xi[i], yi[i]);
    }

    printf("\n======================================================================\n");
    printf("POLINOMIO INTERPOLADOR (coeficientes en DECIMAL)\n");
    printf("======================================================================\n");
    printf("P(x) = ");
    mostrar_polinomio(polinomio, n);

    if (hay_x_hat) {
        double y_hat = evaluar_polinomio(polinomio, n, x_hat);
        printf("\n======================================================================\n");
        printf("EVALUACION EN UN PUNTO\n");
        printf("======================================================================\n");
        printf("  P(%.4f) = y_hat = %.4f\n", x_hat, y_hat);
        /* f_real es None en el original: no hay comparacion contra un valor real */
    }

    /* SALIDA - tabla de puntos muestreados */
    {
        int muestras = 11;
        double a = xi[0], b = xi[0];
        for (i = 1; i < n; i++) {
            if (xi[i] < a) a = xi[i];
            if (xi[i] > b) b = xi[i];
        }
        printf("\n======================================================================\n");
        printf("MUESTREO DE P(x) EN [%.4f, %.4f]\n", a, b);
        printf("======================================================================\n");
        for (i = 0; i < muestras; i++) {
            double xv = a + (b - a) * i / (muestras - 1);
            printf("  x = %10.4f  ->  P(x) = %12.4f\n", xv, evaluar_polinomio(polinomio, n, xv));
        }
    }

    return 0;
}
