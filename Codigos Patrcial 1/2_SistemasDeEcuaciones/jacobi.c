/* ============================================================================
 * METODO DE JACOBI
 *
 * Metodo iterativo para resolver A*x = b: despeja cada x_i de su propia
 * ecuacion usando los valores de la iteracion ANTERIOR completa (a
 * diferencia de Gauss-Seidel, que usa los valores ya actualizados dentro
 * de la misma iteracion). Converge si la matriz es diagonalmente dominante
 * (condicion suficiente, no necesaria).
 *
 * Version en C equivalente a Jacobi.py.
 *
 * NOTA - Como adaptar esto a mas (o menos) incognitas:
 * El codigo de la funcion jacobi() es GENERICO: usa 'n' en todos los loops,
 * asi que funciona para cualquier cantidad de incognitas sin tocar nada de
 * la funcion. Lo unico que hay que cambiar es la seccion de Parametros en
 * main() (la matriz A, el vector b, el vector x0, y el #define N de arriba
 * para que coincida con el tamano nuevo).
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

#define N 3   /* cantidad de incognitas */

int es_diagonal_dominante(double a[N][N], int n) {
    int i, j;
    double suma_fila;
    for (i = 0; i < n; i++) {
        suma_fila = 0.0;
        for (j = 0; j < n; j++) {
            if (j != i) suma_fila += fabs(a[i][j]);
        }
        if (fabs(a[i][i]) <= suma_fila) return 0;
    }
    return 1;
}

double norma_euclidea(double v[N], int n) {
    int i;
    double s = 0.0;
    for (i = 0; i < n; i++) s += v[i] * v[i];
    return sqrt(s);
}

/*
 * Metodo de Jacobi.
 * Resultado en x_out[]; iteracion, error, error_abs y convergio por puntero.
 */
void jacobi(double a[N][N], double b[N], double x0[N], int n,
            double tol, int max_iter, double aii_min,
            double x_out[N], int *iteracion_out, double *error_out,
            double *error_abs_out, int *convergio_out) {
    int i, j, iteracion;
    double x_viejo[N], x_nuevo[N], diff[N];
    double error, error_abs, denominador, suma;

    for (i = 0; i < n; i++) {
        if (fabs(a[i][i]) < aii_min) {
            printf("[X] Elemento diagonal A[%d,%d] = %.2e es (casi) cero. El metodo de Jacobi no puede aplicarse sin reordenar filas.\n",
                   i, i, a[i][i]);
            *iteracion_out = 0;
            *error_out = 0.0;
            *error_abs_out = 0.0;
            *convergio_out = 0;
            return;
        }
    }

    if (!es_diagonal_dominante(a, n)) {
        printf("[WARNING] La matriz no es diagonalmente dominante. El metodo de Jacobi puede no converger.\n");
    } else {
        printf("La matriz es diagonalmente dominante -> Jacobi deberia converger.\n");
    }

    for (i = 0; i < n; i++) x_viejo[i] = x0[i];
    iteracion = 0;
    error = INFINITY;       /* Error porcentual aproximado */
    error_abs = INFINITY;   /* Error absoluto (norma euclidea) */

    printf("\n%4s | ", "Iter");
    for (i = 0; i < n; i++) {
        char buf[16];
        sprintf(buf, "x%d", i + 1);
        if (i > 0) printf(" | ");
        printf("%12s", buf);
    }
    printf(" | %12s | %12s\n", "Error abs", "Error %");
    {
        int total = 15 * n + 34, k;
        for (k = 0; k < total; k++) putchar('-');
        putchar('\n');
    }

    /* ------------------------------------------------------------------
     * NOTA - Criterio de corte:
     * Por defecto el while corta usando 'error' (el PORCENTUAL). Si
     * necesitas cortar por el ABSOLUTO (norma euclidea pura, como esta
     * en el apunte) en su lugar:
     *       while (error_abs > tol && iteracion < max_iter) {
     * ------------------------------------------------------------------ */
    while (error > tol && iteracion < max_iter) {
        for (i = 0; i < n; i++) {
            suma = 0.0;
            for (j = 0; j < n; j++) {
                if (j != i) suma += a[i][j] * x_viejo[j];
            }
            x_nuevo[i] = (b[i] - suma) / a[i][i];
        }

        iteracion++;
        for (i = 0; i < n; i++) diff[i] = x_nuevo[i] - x_viejo[i];
        error_abs = norma_euclidea(diff, n);
        denominador = norma_euclidea(x_nuevo, n);
        error = (denominador != 0.0) ? (error_abs / denominador * 100.0) : error_abs;

        printf("%4d | ", iteracion);
        for (i = 0; i < n; i++) {
            if (i > 0) printf(" | ");
            printf("%12.6f", x_nuevo[i]);
        }
        printf(" | %12.4e | %12.4e\n", error_abs, error);

        for (i = 0; i < n; i++) x_viejo[i] = x_nuevo[i];
    }

    *convergio_out = (error <= tol);
    *iteracion_out = iteracion;
    *error_out = error;
    *error_abs_out = error_abs;
    if (*convergio_out) {
        for (i = 0; i < n; i++) x_out[i] = x_viejo[i];
    }
}

void calcular_errores(double x_aprox[N], double x_exacto[N], int n) {
    int i;
    double diff, error_absoluto = 0.0, norm_exacto = 0.0, error_porcentual;
    for (i = 0; i < n; i++) {
        diff = x_exacto[i] - x_aprox[i];
        error_absoluto += diff * diff;
        norm_exacto += x_exacto[i] * x_exacto[i];
    }
    error_absoluto = sqrt(error_absoluto);
    norm_exacto = sqrt(norm_exacto);
    error_porcentual = error_absoluto / norm_exacto * 100.0;
    printf("Error absoluto exacto (norma euclidea): %e\n", error_absoluto);
    printf("Error porcentual exacto: %.8f%%\n", error_porcentual);
}

int main(void) {
    /* Parametros */
    int n = N;
    double A[N][N] = { {10.0,  3.0,  1.0},
                        { 2.0, -10.0, 3.0},
                        { 1.0,  3.0, 10.0} };
    double b[N] = {14.0, -5.0, 14.0};
    double x0[N] = {0.0, 0.0, 0.0};   /* Si no empieza en 0, cambiar aca */
    double tol = 1e-6;      /* tol en %  (0.000001) */
    int max_iter = 10000;   /* segun el apunte, tope sugerido */

    double x[N], error, error_abs;
    int iteraciones, convergio, i;

    jacobi(A, b, x0, n, tol, max_iter, 1e-10, x, &iteraciones, &error, &error_abs, &convergio);

    if (convergio) {
        printf("\n[OK] Converge en %d iteraciones: x = [", iteraciones);
        for (i = 0; i < n; i++) printf("%.6f%s", x[i], (i < n - 1) ? ", " : "");
        printf("]\n");
        printf("Error aproximado (absoluto): %e\n", error_abs);
        printf("Error aproximado (porcentual): %e\n", error);
    } else {
        printf("\n[X] No converge despues de %d iteraciones.\n", iteraciones);
    }

    /*
    {
        double x_exacta[N] = {1.0, 1.0, 1.0};
        calcular_errores(x, x_exacta, n);
    }
    */

    return 0;
}
