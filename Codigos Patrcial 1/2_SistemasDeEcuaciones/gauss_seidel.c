/* ============================================================================
 * METODO DE GAUSS-SEIDEL
 *
 * Igual que Jacobi (metodo iterativo para A*x = b), pero cada x_i usa los
 * valores YA ACTUALIZADOS de x_j (j < i) dentro de la misma iteracion, en
 * vez de esperar a la iteracion siguiente. Esto suele hacerlo converger
 * mas rapido que Jacobi.
 *
 * Version en C equivalente a Gauss-Seidel.py.
 *
 * NOTA - Como adaptar esto a mas (o menos) incognitas: igual que en Jacobi.
 * Cambiar A (n x n), b (tamano n) y x0 (tamano n) en main(), y el #define N.
 * El resto de la funcion es generico (usa 'n').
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
 * Metodo de Gauss-Seidel.
 * Resultado en x_out[]; iteracion, error, error_abs y convergio por puntero.
 */
void gauss_seidel(double a[N][N], double b[N], double x0[N], int n,
                   double tol, int max_iter, double aii_min,
                   double x_out[N], int *iteracion_out, double *error_out,
                   double *error_abs_out, int *convergio_out) {
    int i, j, iteracion;
    double x[N], x_viejo[N], diff[N];
    double error, error_abs, denominador, s;

    /* Chequeo de ceros en la diagonal (problema DURO, corta la ejecucion) */
    for (i = 0; i < n; i++) {
        if (fabs(a[i][i]) < aii_min) {
            printf("[X] Elemento diagonal A[%d,%d] = %.2e es (casi) cero. Gauss-Seidel no puede aplicarse sin reordenar filas.\n",
                   i, i, a[i][i]);
            *iteracion_out = 0;
            *error_out = 0.0;
            *error_abs_out = 0.0;
            *convergio_out = 0;
            return;
        }
    }

    /* Advertencia (apunte): dominancia diagonal es condicion suficiente
     * pero no necesaria -> avisamos pero NO detenemos la ejecucion. */
    if (!es_diagonal_dominante(a, n)) {
        printf("[WARNING] La matriz no es diagonalmente dominante. Gauss-Seidel puede no converger.\n");
    } else {
        printf("La matriz es diagonalmente dominante -> Gauss-Seidel deberia converger.\n");
    }

    for (i = 0; i < n; i++) x[i] = x0[i];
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
     * Por defecto el while corta usando 'error' (el PORCENTUAL), igual
     * que en Jacobi. Si necesitas cortar por el ABSOLUTO (norma euclidea
     * pura, como esta en el apunte) en su lugar:
     *       cambiar la condicion del if de abajo por: error_abs <= tol
     * ------------------------------------------------------------------ */
    /* Estructura do-while (corre al menos una vez), tal como pide el apunte. */
    do {
        iteracion++;
        for (i = 0; i < n; i++) x_viejo[i] = x[i];

        for (i = 0; i < n; i++) {
            s = 0.0;
            for (j = 0; j < n; j++) {
                if (j != i) s += a[i][j] * x[j];   /* x[j] con j<i ya esta actualizado (Gauss-Seidel) */
            }
            x[i] = (b[i] - s) / a[i][i];
        }

        for (i = 0; i < n; i++) diff[i] = x[i] - x_viejo[i];
        error_abs = norma_euclidea(diff, n);
        denominador = norma_euclidea(x, n);
        error = (denominador != 0.0) ? (error_abs / denominador * 100.0) : error_abs;

        printf("%4d | ", iteracion);
        for (i = 0; i < n; i++) {
            if (i > 0) printf(" | ");
            printf("%12.6f", x[i]);
        }
        printf(" | %12.4e | %12.4e\n", error_abs, error);

    } while (!(error <= tol || iteracion >= max_iter));

    *convergio_out = (error <= tol);
    *iteracion_out = iteracion;
    *error_out = error;
    *error_abs_out = error_abs;
    if (*convergio_out) {
        for (i = 0; i < n; i++) x_out[i] = x[i];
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
    double A[N][N] = { 
						{5,1,-2},
						{1,-4,2},
						{0,2,5},
					
						
						};
    double b[N] = {16,-19,-14};
    double x0[N] = {0, 0, 0};
    double tol = 1e-4;      /* tol en % */
    int max_iter = 1000;

    double x[N], error, error_abs;
    int iteraciones, convergio, i;

    gauss_seidel(A, b, x0, n, tol, max_iter, 1e-10, x, &iteraciones, &error, &error_abs, &convergio);

    if (convergio) {
        /* Formateo prolijo para el resultado final (redondeado a 6 decimales). */
        printf("\n[OK] Converge en %d iteraciones: x = [", iteraciones);
        for (i = 0; i < n; i++) printf("%.6f%s", x[i], (i < n - 1) ? ", " : "");
        printf("]\n");
        printf("Error aproximado (absoluto): %e\n", error_abs);
        printf("Error aproximado (porcentual): %e\n", error);

        {
            double Ax[N];
            int j;
            printf("Verificacion A*x = [");
            for (i = 0; i < n; i++) {
                double s = 0.0;
                for (j = 0; j < n; j++) s += A[i][j] * x[j];
                Ax[i] = s;
                printf("%.6f%s", Ax[i], (i < n - 1) ? ", " : "");
            }
            printf("]\n");
            printf("b               = [");
            for (i = 0; i < n; i++) printf("%.6f%s", b[i], (i < n - 1) ? ", " : "");
            printf("]\n");
        }
    } else {
        printf("\n[X] No converge despues de %d iteraciones.\n", iteraciones);
    }

    /*
    {
        double x_exacta[N] = {1, 2, 3, 4, 5, 6};
        calcular_errores(x, x_exacta, n);
    }
    */

    return 0;
}
