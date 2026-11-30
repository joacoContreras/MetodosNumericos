#include <stdio.h>
#include <math.h>

#define N 4  /* cantidad de nodos */

void imprimir_matriz_aumentada(double A[N][N], double b[N], int n) {
    int i, j;
    for (i = 0; i < n; i++) {
        printf("Fila %d |", i);
        for (j = 0; j < n; j++) printf(" %12.4f", A[i][j]);
        printf(" | %12.4f\n", b[i]);
    }
}

void eliminacion_gaussiana(double A_in[N][N], double b_in[N], int n,
                            int mostrar_pasos, double tol_singular,
                            double x[N], int *resuelto) {
    double A[N][N], b[N];
    int i, j, k, max_index;
    double factor, suma, tmp;

    for (i = 0; i < n; i++) {
        b[i] = b_in[i];
        for (j = 0; j < n; j++) A[i][j] = A_in[i][j];
    }

    if (mostrar_pasos) {
        printf("Matriz aumentada inicial:\n");
        imprimir_matriz_aumentada(A, b, n);
        printf("\n");
    }

    for (i = 0; i < n; i++) {
        max_index = i;
        for (k = i + 1; k < n; k++) {
            if (fabs(A[k][i]) > fabs(A[max_index][i])) max_index = k;
        }
        if (fabs(A[max_index][i]) < tol_singular) {
            printf("[X] El sistema no tiene solucion unica (columna %d sin pivote valido).\n", i);
            *resuelto = 0;
            return;
        }

        if (max_index != i) {
            for (j = 0; j < n; j++) {
                tmp = A[i][j]; A[i][j] = A[max_index][j]; A[max_index][j] = tmp;
            }
            tmp = b[i]; b[i] = b[max_index]; b[max_index] = tmp;
            if (mostrar_pasos) {
                printf("Intercambio de filas %d <-> %d (pivoteo parcial)\n", i, max_index);
            }
        }

        for (j = i + 1; j < n; j++) {
            factor = A[j][i] / A[i][i];
            for (k = i; k < n; k++) A[j][k] -= factor * A[i][k];
            b[j] -= factor * b[i];
        }

        if (mostrar_pasos) {
            printf("Despues de eliminar la columna %d:\n", i);
            imprimir_matriz_aumentada(A, b, n);
            printf("\n");
        }
    }

    for (i = n - 1; i >= 0; i--) {
        suma = 0.0;
        for (j = i + 1; j < n; j++) suma += A[i][j] * x[j];
        x[i] = (b[i] - suma) / A[i][i];
    }

    *resuelto = 1;
}

/*
 * Encuentra los coeficientes del polinomio interpolador armando la matriz
 * de Vandermonde A[i][j] = xi^j y resolviendo A*a = y.
 */
void interpolacion_polinomial(double xi[N], double yi[N], int n, int mostrar_pasos,
                               double coef[N], int *resuelto) {
    double A[N][N];
    int i, j;

    /* Chequeo (mismo requisito que Lagrange): nodos xi distintos. */
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            if (xi[i] == xi[j]) {
                printf("[X] Hay nodos xi repetidos. La interpolacion requiere todos los xi distintos.\n");
                *resuelto = 0;
                return;
            }
        }
    }

    /* Armado de la matriz de Vandermonde: A[i][j] = xi^j */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            A[i][j] = pow(xi[i], j);
        }
    }

    if (mostrar_pasos) {
        printf("Matriz de Vandermonde A (A[i][j] = xi^j):\n");
        imprimir_matriz_aumentada(A, yi, n);
        printf("\n");
    }

    eliminacion_gaussiana(A, yi, n, mostrar_pasos, 1e-10, coef, resuelto);
}

double evaluar_polinomio(double coef[N], int n, double x_hat) {
    int i;
    double suma = 0.0;
    for (i = 0; i < n; i++) suma += coef[i] * pow(x_hat, i);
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

void calcular_errores(double y_aprox, double y_exacto) {
    double error_absoluto = fabs(y_exacto - y_aprox);
    double error_porcentual = (y_exacto != 0.0) ? fabs(error_absoluto / y_exacto) * 100.0 : error_absoluto;
    printf("Error absoluto exacto: %e\n", error_absoluto);
    printf("Error porcentual exacto: %.8f%%\n", error_porcentual);
}

int main(void) {
    /* Parametros */
    double xi[N] = {2,3,4,5};
    double yi[N] = {1,0.7,-0.2,-1};
    double x_hat = 1.6;
    int hay_x_hat = 1;
    int n = N;
    int i;

    double coef[N];
    int resuelto;

    interpolacion_polinomial(xi, yi, n, 1, coef, &resuelto);

    if (resuelto) {
        printf("\n[OK] Coeficientes encontrados: a = [");
        for (i = 0; i < n; i++) printf("%.6f%s", coef[i], (i < n - 1) ? ", " : "");
        printf("]\n");
        printf("Polinomio interpolador: P(x) = ");
        mostrar_polinomio(coef, n);

        /* Verificacion final: P(xi) debe coincidir con yi en TODOS los nodos */
        printf("\nVerificacion P(xi) == yi:\n");
        {
            double residuo_total = 0.0;
            for (i = 0; i < n; i++) {
                double p_val = evaluar_polinomio(coef, n, xi[i]);
                double diff = fabs(p_val - yi[i]);
                residuo_total += diff;
                printf("  x=%.4f: P(x)=%.4f, y esperado=%.4f, diferencia=%.2e\n", xi[i], p_val, yi[i], diff);
            }
            if (residuo_total > 1e-4) {
                printf("[ADVERTENCIA] La suma de diferencias (%.4e) es mayor a lo esperado para un metodo exacto.\n", residuo_total);
            }
        }

        /* Evaluacion en x_hat */
        if (hay_x_hat) {
            double y_hat = evaluar_polinomio(coef, n, x_hat);
            printf("\nInterpolando en x_hat = %.4f:\n", x_hat);
            printf("  P(%.4f) = y_hat = %.4f\n", x_hat, y_hat);
            /* f_real es None en el original: no hay comparacion contra un valor real */
        }

        /* Tabla de puntos muestreados  */
        {
            int muestras = 11;
            double a_rango = xi[0], b_rango = xi[0];
            for (i = 1; i < n; i++) {
                if (xi[i] < a_rango) a_rango = xi[i];
                if (xi[i] > b_rango) b_rango = xi[i];
            }
            printf("\nMuestreo de P(x) en [%.4f, %.4f]:\n", a_rango, b_rango);
            for (i = 0; i < muestras; i++) {
                double xv = a_rango + (b_rango - a_rango) * i / (muestras - 1);
                printf("  x = %10.4f  ->  P(x) = %12.4f\n", xv, evaluar_polinomio(coef, n, xv));
            }
        }
    } else {
        printf("[X] No se pudo resolver el sistema.\n");
    }

    return 0;
}
