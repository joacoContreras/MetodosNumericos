/* ============================================================================
 * REGRESION POLINOMIAL GENERALIZADA (grado p cualquiera)
 *
 * Ajusta un polinomio de grado p: P(x) = a0 + a1*x + ... + ap*x^p que
 * minimiza el error cuadratico total, armando y resolviendo el sistema
 * A*a = b tal como indica el apunte:
 *     A[l][m] = sum(xi^(l+m))   para l,m = 0,...,p
 *     b[l]    = sum(yi*xi^l)    para l = 0,...,p
 *
 * Reutilizamos la Eliminacion Gaussiana ya estandarizada (copia local).
 *
 * Version en C equivalente a Regresion(Generalizada).py.
 *
 * NOTA - Como adaptar esto a otro problema (dataset y/o grado distinto):
 * Cambiar xi[], yi[], TAM (cantidad de puntos) y P (grado del polinomio,
 * p=1 lineal, p=2 cuadratica, etc.) en la seccion de Parametros de main().
 * xi debe tener AL MENOS (P+1) puntos distintos para que el sistema tenga
 * solucion unica.
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

#define TAM 6   /* cantidad de puntos (xi/yi) */
#define P 2      /* grado del polinomio: p=1 -> lineal, p=2 -> cuadratica, etc. */
#define NCOEF (P + 1)   /* cantidad de coeficientes (a0...ap) */

void imprimir_matriz_aumentada(double A[NCOEF][NCOEF], double b[NCOEF], int n) {
    int i, j;
    for (i = 0; i < n; i++) {
        printf("Fila %d |", i);
        for (j = 0; j < n; j++) printf(" %14.4f", A[i][j]);
        printf(" | %14.4f\n", b[i]);
    }
}

void eliminacion_gaussiana(double A_in[NCOEF][NCOEF], double b_in[NCOEF], int n,
                            int mostrar_pasos, double tol_singular,
                            double x[NCOEF], int *resuelto) {
    double A[NCOEF][NCOEF], b[NCOEF];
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
 * Ajusta un polinomio de grado p (tam = p+1 coeficientes) a los datos (xi,yi).
 */
void regresion_polinomial(double xi[TAM], double yi[TAM], int n, int p, int mostrar_pasos,
                           double coef[NCOEF], int *resuelto) {
    int tam = p + 1;
    double A[NCOEF][NCOEF], b[NCOEF];
    int l, m, i;

    for (l = 0; l < tam; l++) {
        double sumaxy = 0.0;
        for (i = 0; i < n; i++) sumaxy += pow(xi[i], l) * yi[i];
        b[l] = sumaxy;

        for (m = 0; m < tam; m++) {
            double sumax = 0.0;
            for (i = 0; i < n; i++) sumax += pow(xi[i], l + m);
            A[l][m] = sumax;
        }
    }

    if (mostrar_pasos) {
        printf("Matriz aumentada del sistema (grado p=%d):\n", p);
        imprimir_matriz_aumentada(A, b, tam);
        printf("\n");
    }

    eliminacion_gaussiana(A, b, tam, mostrar_pasos, 1e-10, coef, resuelto);
}

double evaluar_polinomio(double coef[NCOEF], int p, double x_val) {
    int i;
    double suma = 0.0;
    for (i = 0; i <= p; i++) suma += coef[i] * pow(x_val, i);
    return suma;
}

void mostrar_polinomio(double coef[NCOEF], int p) {
    int i, primero = 1;
    for (i = p; i >= 0; i--) {
        double c = coef[i];
        if (fabs(c) < 1e-12) continue;
        if (!primero) printf(c < 0 ? " - " : " + ");
        else if (c < 0) printf("-");
        primero = 0;
        if (i == 0) printf("%.6f", fabs(c));
        else if (i == 1) printf("%.6f*x", fabs(c));
        else printf("%.6f*x^%d", fabs(c), i);
    }
    printf("\n");
}

int main(void) {
    /* Parametros */
    double xi[TAM] = {0.2,0.6,1.3,1.4,1.8,2};
    double yi[TAM] = {-0.94,-0.26,2.35,2.94,5.45,7.20};
    int n = TAM;
    int p = P;
    int i;

    double coef[NCOEF];
    int resuelto;

    regresion_polinomial(xi, yi, n, p, 1, coef, &resuelto);

    if (resuelto) {
        double fi[TAM];
        double ym = 0.0, e, St, r2, r;

        printf("\n[OK] Coeficientes encontrados: a = [");
        for (i = 0; i < NCOEF; i++) printf("%.6f%s", coef[i], (i < NCOEF - 1) ? ", " : "");
        printf("]\n");
        printf("Polinomio de grado %d: P(x) = ", p);
        mostrar_polinomio(coef, p);

        for (i = 0; i < n; i++) {
            fi[i] = evaluar_polinomio(coef, p, xi[i]);
            ym += yi[i];
        }
        ym /= n;

        e = 0.0;
        St = 0.0;
        for (i = 0; i < n; i++) {
            e += (yi[i] - fi[i]) * (yi[i] - fi[i]);
            St += (yi[i] - ym) * (yi[i] - ym);
        }
        r2 = (St != 0.0) ? (1 - e / St) : 0.0;   /* coef. de determinacion (generalizado a cualquier p) */
        r = (r2 >= 0) ? sqrt(r2) : NAN;

        printf("\n======================================================================\n");
        printf("TABLA DE DATOS Y AJUSTE\n");
        printf("======================================================================\n");
        printf("%3s | %8s | %8s | %8s | %10s | %10s\n", "i", "xi", "yi", "P(xi)", "error", "error^2");
        printf("------------------------------------------------------------\n");
        for (i = 0; i < n; i++) {
            double err = yi[i] - fi[i];
            printf("%3d | %8.4f | %8.4f | %8.4f | %10.4f | %10.4f\n", i, xi[i], yi[i], fi[i], err, err * err);
        }

        printf("\n======================================================================\n");
        printf("RESULTADOS\n");
        printf("======================================================================\n");
        printf(" e  (suma de errores al cuadrado)   = %.6f\n", e);
        printf(" St (suma de variacion total al cuadrado) = %.6f\n", St);
        printf(" Coeficiente de correlacion   r  = %.6f\n", r);
        printf(" Coeficiente de determinacion r^2 = %.6f\n", r2);
        printf(" %.2f%% de los datos estan descritos en el modelo de grado %d\n", floor(r2 * 100.0 * 100.0 + 0.5) / 100.0, p);
    } else {
        printf("[X] No se pudo resolver el sistema.\n");
    }

    return 0;
}
