/* ============================================================================
 * REGRESION POR MINIMOS CUADRADOS (recta: f(x) = a0 + a1*x)
 *
 * Ajusta la recta que minimiza la suma de los residuos al cuadrado, usando
 * las formulas cerradas de minimos cuadrados para grado 1.
 *
 * Version en C equivalente a MinimosCuadrados_Regresion.py.
 *
 * NOTA sobre la formula de 'r' en el apunte:
 * El apunte define r = sqrt(|e - St| / St) (e = suma de errores al cuadrado,
 * St = variacion total). Es lo que usa este codigo, igual que
 * regresion_generalizada.c y regresion_no_polinomial.c (r siempre >= 0).
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

#define N 5   /* cantidad de puntos */

int main(void) {
    /* INGRESO */
    double xi[N] = {1, 1.2, 1.5, 1.75, 2};
    double yi[N] = {-0.148,-0.040,0.181,0.419,0.7};
    int n = N;
    int i;

    /* PROCEDIMIENTO */
    double xm = 0.0, ym = 0.0, sx = 0.0, sy = 0.0, sxy = 0.0, sx2 = 0.0;
    double a0, a1;
    double fi[N];
    double e, St;
    double r, r2, r2_porcentaje;

    for (i = 0; i < n; i++) {
        sx += xi[i];
        sy += yi[i];
        sxy += xi[i] * yi[i];
        sx2 += xi[i] * xi[i];
    }
    xm = sx / n;
    ym = sy / n;

    /* coeficientes a0 y a1 (para f(x) = a0 + a1*x) */
    a1 = (n * sxy - sx * sy) / (n * sx2 - sx * sx);
    a0 = ym - a1 * xm;

    for (i = 0; i < n; i++) fi[i] = a0 + a1 * xi[i];

    /* Error total (e) y variacion total (St), tal como pide el apunte */
    e = 0.0;
    St = 0.0;
    for (i = 0; i < n; i++) {
        e += (yi[i] - fi[i]) * (yi[i] - fi[i]);
        St += (yi[i] - ym) * (yi[i] - ym);
    }

    /* coeficiente de correlacion segun el apunte: r = sqrt(|e - St| / St) */
    r = sqrt(fabs(e - St) / St);

    /* coeficiente de determinacion */
    r2 = r * r;
    r2_porcentaje = floor(r2 * 100.0 * 100.0 + 0.5) / 100.0;   /* redondeo a 2 decimales */

    /* SALIDA */
    printf("======================================================================\n");
    printf("TABLA DE DATOS Y AJUSTE\n");
    printf("======================================================================\n");
    printf("%3s | %8s | %8s | %8s | %10s | %10s\n", "i", "xi", "yi", "f(xi)", "error", "error^2");
    printf("------------------------------------------------------------\n");
    for (i = 0; i < n; i++) {
        double err = yi[i] - fi[i];
        printf("%3d | %8.4f | %8.4f | %8.4f | %10.4f | %10.4f\n", i, xi[i], yi[i], fi[i], err, err * err);
    }

    printf("\n======================================================================\n");
    printf("RESULTADOS\n");
    printf("======================================================================\n");
    printf(" f(x) = %.6f + %.6f*x\n", a0, a1);
    printf(" e  (suma de errores al cuadrado)   = %.6f\n", e);
    printf(" St (suma de variacion total al cuadrado) = %.6f\n", St);
    printf(" Coeficiente de correlacion   r  = %.6f\n", r);
    printf(" Coeficiente de determinacion r^2 = %.6f\n", r2);
    printf(" %.2f%% de los datos estan descritos en el modelo lineal\n", r2_porcentaje);

    return 0;
}
