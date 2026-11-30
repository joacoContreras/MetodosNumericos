/* ============================================================================
 * METODO DE RELAJACION (SOR - Successive Over-Relaxation)
 *
 * Generaliza Gauss-Seidel con un factor de relajacion w:
 *   w = 1       -> Gauss-Seidel puro
 *   0 < w < 1   -> SUBRELAJACION (para forzar convergencia en sistemas que
 *                  no convergian con Gauss-Seidel)
 *   1 < w < 2   -> SOBRERRELAJACION (para acelerar un sistema que ya
 *                  convergia)
 *
 * Se arma la descomposicion A = D - L - U (D diagonal, L y U con el signo
 * cambiado de la parte inferior/superior de A, tal como pide el apunte) y
 * se itera con la forma matricial x_nuevo = B*x_viejo + f, donde:
 *   B = inv(D - w*L) * ((1-w)*D + w*U)
 *   f = w * inv(D - w*L) * b
 *
 * Version en C equivalente a Relajacion.py.
 *
 * ADAPTACION NECESARIA: Python calcula B y f con np.linalg.inv(), que no
 * tiene equivalente directo en C estandar. Como (D - w*L) es SIEMPRE
 * triangular inferior (por construccion), en vez de programar una inversion
 * de matriz generica se resuelve (D - w*L)*B = RHS y (D - w*L)*f = w*b por
 * SUSTITUCION HACIA ADELANTE, que da matematicamente el mismo resultado que
 * "multiplicar por la inversa" pero es mucho mas simple de programar.
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

#define N 3   /* cantidad de incognitas */

void get_D(double a[N][N], int n, double D[N][N]) {
    int i, j;
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) D[i][j] = 0.0;
    for (i = 0; i < n; i++) D[i][i] = a[i][i];
}

void get_L(double a[N][N], int n, double L[N][N]) {
    int i, j;
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) L[i][j] = 0.0;
    for (i = 1; i < n; i++) {
        for (j = 0; j < i; j++) L[i][j] = -a[i][j];
    }
}

void get_U(double a[N][N], int n, double U[N][N]) {
    int i, j;
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) U[i][j] = 0.0;
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) U[i][j] = -a[i][j];
    }
}

/* Resuelve M*y = rhs por sustitucion hacia adelante, donde M es triangular
 * inferior (M[i][j] = 0 para j > i) con diagonal no nula. */
void resolver_triangular_inferior(double M[N][N], double rhs[N], int n, double y[N]) {
    int i, k;
    double s;
    for (i = 0; i < n; i++) {
        s = rhs[i];
        for (k = 0; k < i; k++) s -= M[i][k] * y[k];
        y[i] = s / M[i][i];
    }
}

/* B = inv(D - w*L) * ((1-w)*D + w*U), calculado columna por columna
 * resolviendo (D - w*L)*B[:,j] = RHS[:,j] por sustitucion hacia adelante. */
void get_B(double D[N][N], double L[N][N], double U[N][N], double w, int n, double B[N][N]) {
    double M[N][N], RHS[N][N], col[N], y[N];
    int i, j;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            M[i][j] = D[i][j] - w * L[i][j];
            RHS[i][j] = (1 - w) * D[i][j] + w * U[i][j];
        }
    }
    for (j = 0; j < n; j++) {
        for (i = 0; i < n; i++) col[i] = RHS[i][j];
        resolver_triangular_inferior(M, col, n, y);
        for (i = 0; i < n; i++) B[i][j] = y[i];
    }
}

/* f = w * inv(D - w*L) * b */
void get_f(double D[N][N], double L[N][N], double w, double b[N], int n, double f[N]) {
    double M[N][N], rhs[N];
    int i, j;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) M[i][j] = D[i][j] - w * L[i][j];
        rhs[i] = w * b[i];
    }
    resolver_triangular_inferior(M, rhs, n, f);
}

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
 * Metodo de Relajacion (SOR).
 * Resultado en x_out[]; iteracion, error, error_abs y convergio por puntero.
 */
void relajacion(double a[N][N], double b[N], double x0[N], double w, int n,
                 double tol, int max_iter, double aii_min,
                 double x_out[N], int *iteracion_out, double *error_out,
                 double *error_abs_out, int *convergio_out) {
    int i, j, iteracion;
    double D[N][N], L[N][N], U[N][N], B[N][N], f[N];
    double x[N], x_viejo[N], diff[N];
    double error, error_abs, denominador;

    /* Chequeo de ceros en la diagonal (problema DURO, corta la ejecucion) */
    for (i = 0; i < n; i++) {
        if (fabs(a[i][i]) < aii_min) {
            printf("[X] Elemento diagonal A[%d,%d] = %.2e es (casi) cero. No se puede aplicar el metodo.\n",
                   i, i, a[i][i]);
            *iteracion_out = 0; *error_out = 0.0; *error_abs_out = 0.0; *convergio_out = 0;
            return;
        }
    }

    /* Validacion del rango de omega, tal como pide el apunte: w en [0,2) */
    if (!(0 <= w && w < 2)) {
        printf("[X] w = %g esta fuera del rango valido [0, 2). No se puede continuar.\n", w);
        *iteracion_out = 0; *error_out = 0.0; *error_abs_out = 0.0; *convergio_out = 0;
        return;
    }

    if (w == 1.0) {
        printf("w = 1 -> el metodo se reduce a Gauss-Seidel puro.\n");
    } else if (w < 1.0) {
        printf("w = %g -> SUBRELAJACION (para forzar convergencia en sistemas que no convergian).\n", w);
    } else {
        printf("w = %g -> SOBRERRELAJACION (para acelerar un sistema que ya convergia).\n", w);
    }

    /* Advertencia (apunte): dominancia diagonal es condicion suficiente
     * pero no necesaria -> avisamos pero NO detenemos la ejecucion. */
    if (!es_diagonal_dominante(a, n)) {
        printf("[WARNING] La matriz no es diagonalmente dominante. El metodo puede no converger (probar ajustar w).\n");
    } else {
        printf("La matriz es diagonalmente dominante -> el metodo deberia converger.\n");
    }

    get_D(a, n, D);
    get_L(a, n, L);
    get_U(a, n, U);
    get_B(D, L, U, w, n, B);
    get_f(D, L, w, b, n, f);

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
     * que en Jacobi/Gauss-Seidel. Si necesitas cortar por el ABSOLUTO
     * (norma euclidea pura) en su lugar, cambiar la condicion del if de
     * abajo por: error_abs <= tol
     * ------------------------------------------------------------------ */
    do {
        for (i = 0; i < n; i++) x_viejo[i] = x[i];

        for (i = 0; i < n; i++) {
            double s = 0.0;
            for (j = 0; j < n; j++) s += B[i][j] * x_viejo[j];
            x[i] = s + f[i];
        }
        iteracion++;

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

    /* Verificacion final: comparar A*x contra b directamente. */
    if (*convergio_out) {
        double residuo = 0.0, diff2;
        for (i = 0; i < n; i++) {
            double s = 0.0;
            for (j = 0; j < n; j++) s += a[i][j] * x[j];
            diff2 = s - b[i];
            residuo += diff2 * diff2;
        }
        residuo = sqrt(residuo);
        if (residuo > 1e-4) {
            printf("[ADVERTENCIA] El error entre iteraciones bajo de tol, pero ||A*x - b|| = %.4e no esta tan cerca de 0. Revisar resultado.\n",
                   residuo);
        }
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
    double A[N][N] = { {10.0, 3.0, 1.0},
                        {2.0, -10.0, 3.0},
                        {1.0, 3.0, 10.0} };
    double b[N] = {14.0, -5.0, 14.0};
    double x0[N] = {1.0, 1.0, 2.0};
    double tol = 1e-6;   /* tol en % */
    double w = 1.2;      /* 0<w<1: subrelajacion | w=1: Gauss-Seidel | 1<w<2: sobrerrelajacion (SOR) */
    int max_iter = 1000;

    double x[N], error, error_abs;
    int iteraciones, convergio, i;

    relajacion(A, b, x0, w, n, tol, max_iter, 1e-10, x, &iteraciones, &error, &error_abs, &convergio);

    if (convergio) {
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
        double x_exacta[N] = {1, 1, 1};
        calcular_errores(x, x_exacta, n);
    }
    */

    return 0;
}
