/* ============================================================================
 * ELIMINACION GAUSSIANA con pivoteo parcial
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

#define N 3   /* cantidad de incognitas (A es NxN, b y x son de tamano N) */

void imprimir_matriz_aumentada(double A[N][N], double b[N], int n) {
    int i, j;
    for (i = 0; i < n; i++) {
        printf("Fila %d |", i);
        for (j = 0; j < n; j++) {
            printf(" %12.4f", A[i][j]);
        }
        printf(" | %12.4f\n", b[i]);
    }
}

/*
 * Eliminacion gaussiana con pivoteo parcial.
 * Trabaja sobre COPIAS locales de A y b (igual que A.copy()/b.copy() en
 * Python), asi que la matriz original que pasa el llamador no se modifica.
 * Resultado x[] por parametro; *resuelto indica si el sistema tiene
 * solucion unica.
 */
void eliminacion_gaussiana(double A_in[N][N], double b_in[N], int n,
                            int mostrar_pasos, double tol_singular,
                            double x[N], int *resuelto) {
    double A[N][N], b[N];
    int i, j, k, max_index;
    double factor, suma, tmp, diag_original, mejor_pivote;
    int columnas_necesario = 0, columnas_recomendable = 0;

    for (i = 0; i < n; i++) {
        b[i] = b_in[i];
        for (j = 0; j < n; j++) A[i][j] = A_in[i][j];
    }

    if (mostrar_pasos) {
        printf("Matriz aumentada inicial:\n");
        imprimir_matriz_aumentada(A, b, n);
        printf("\n");
    }

    /* ------------------------------------------------------------------
     * Triangulacion (eliminacion hacia adelante, con pivoteo parcial)
     * ------------------------------------------------------------------ */
    for (i = 0; i < n; i++) {
        max_index = i;
        for (k = i + 1; k < n; k++) {
            if (fabs(A[k][i]) > fabs(A[max_index][i])) max_index = k;
        }

        /* A diferencia de los metodos iterativos, aca NO hay margen: si ni
         * el mejor pivote disponible sirve, el sistema NO tiene solucion
         * unica (es singular). No tiene sentido "avisar y seguir" como con
         * la dominancia diagonal -- sin pivote valido no hay forma de
         * continuar la eliminacion. */
        if (fabs(A[max_index][i]) < tol_singular) {
            printf("[X] El sistema no tiene solucion unica (columna %d sin pivote valido, todos < %.0e).\n",
                   i, tol_singular);
            *resuelto = 0;
            return;
        }

        /* Analisis de necesidad del pivoteo parcial para esta columna:
         * - NECESARIO: el pivote original era practicamente nulo (< tol),
         *   sin el intercambio la eliminacion fallaria (division por ~0).
         * - RECOMENDABLE: el pivote original no era nulo, pero existia otro
         *   mayor en valor absoluto; el intercambio no era obligatorio para
         *   obtener solucion, pero reduce el error de redondeo (estabilidad
         *   numerica), sobre todo si la diferencia de magnitudes es grande.
         * - Si max_index == i, el pivote original ya era el mayor: no hizo
         *   falta pivotear en esta columna. */
        diag_original = fabs(A[i][i]);
        mejor_pivote = fabs(A[max_index][i]);
        if (max_index != i) {
            if (diag_original < tol_singular) {
                columnas_necesario++;
                if (mostrar_pasos) {
                    printf("Columna %d: pivoteo NECESARIO (pivote original ~0, %.4e).\n", i, diag_original);
                }
            } else {
                columnas_recomendable++;
                if (mostrar_pasos) {
                    printf("Columna %d: pivoteo RECOMENDABLE (pivote original %.4e < mejor disponible %.4e; no era obligatorio pero mejora la estabilidad numerica).\n",
                           i, diag_original, mejor_pivote);
                }
            }
        } else if (mostrar_pasos) {
            printf("Columna %d: no hizo falta pivotear (el pivote original ya era el mayor, %.4e).\n", i, diag_original);
        }

        if (max_index != i) {
            for (j = 0; j < n; j++) {
                tmp = A[i][j];
                A[i][j] = A[max_index][j];
                A[max_index][j] = tmp;
            }
            tmp = b[i];
            b[i] = b[max_index];
            b[max_index] = tmp;
            if (mostrar_pasos) {
                printf("Intercambio de filas %d <-> %d (pivoteo parcial)\n", i, max_index);
            }
        }

        for (j = i + 1; j < n; j++) {
            factor = A[j][i] / A[i][i];
            for (k = i; k < n; k++) {
                A[j][k] -= factor * A[i][k];
            }
            b[j] -= factor * b[i];
        }

        if (mostrar_pasos) {
            printf("Despues de eliminar la columna %d:\n", i);
            imprimir_matriz_aumentada(A, b, n);
            printf("\n");
        }
    }

    if (mostrar_pasos) {
        /* Comentario resumen: si el pivoteo parcial hizo falta o no, y en
         * que medida (necesario para poder resolver vs. recomendable por
         * estabilidad numerica). */
        printf("Resumen pivoteo parcial: %d columna(s) donde fue NECESARIO, %d columna(s) donde fue RECOMENDABLE, %d columna(s) donde NO hizo falta.\n\n",
               columnas_necesario, columnas_recomendable, n - columnas_necesario - columnas_recomendable);
    }

    /* ------------------------------------------------------------------
     * Sustitucion hacia atras
     * ------------------------------------------------------------------ */
    for (i = n - 1; i >= 0; i--) {
        suma = 0.0;
        for (j = i + 1; j < n; j++) suma += A[i][j] * x[j];
        x[i] = (b[i] - suma) / A[i][i];
    }

    *resuelto = 1;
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
    double A[N][N] = 	{{5,1,-2},
						{1,-4,2},
						{0,2,5}};
    double b[N] = {16,-19,-14};
    double x[N];
    int resuelto;
    int i, j;

    eliminacion_gaussiana(A, b, n, 1, 1e-10, x, &resuelto);

    if (resuelto) {
        printf("[OK] Solucion encontrada: x = [");
        for (i = 0; i < n; i++) printf("%.6f%s", x[i], (i < n - 1) ? ", " : "");
        printf("]\n");

        /* Verificacion final: comparar A*x contra b directamente (a diferencia
         * de los metodos iterativos, aca se espera que coincida CASI exacto,
         * el unico error posible es de redondeo de punto flotante). */
        {
            double Ax[N];
            double residuo = 0.0, diff;

            for (i = 0; i < n; i++) {
                double s = 0.0;
                for (j = 0; j < n; j++) s += A[i][j] * x[j];
                Ax[i] = s;
            }

            printf("Verificacion A*x = [");
            for (i = 0; i < n; i++) printf("%.6f%s", Ax[i], (i < n - 1) ? ", " : "");
            printf("]\n");
            printf("b               = [");
            for (i = 0; i < n; i++) printf("%.6f%s", b[i], (i < n - 1) ? ", " : "");
            printf("]\n");

            for (i = 0; i < n; i++) {
                diff = Ax[i] - b[i];
                residuo += diff * diff;
            }
            residuo = sqrt(residuo);
            if (residuo > 1e-6) {
                printf("[ADVERTENCIA] ||A*x - b|| = %.4e mas grande de lo esperado para un metodo exacto. Revisar.\n",
                       residuo);
            }
        }
    } else {
        printf("[X] No se pudo resolver el sistema.\n");
    }

    /*
    {
        double x_exacta[N] = { 0.0, 0.0 };
        calcular_errores(x, x_exacta, n);
    }
    */

    return 0;
}
