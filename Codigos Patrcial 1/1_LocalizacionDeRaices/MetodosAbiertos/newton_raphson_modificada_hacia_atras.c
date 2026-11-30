/* ============================================================================
 * NEWTON-RAPHSON MODIFICADO (con derivada numerica - diferencia hacia atras
 * de 3 puntos)
 *
 * QUE HACE DISTINTO?
 * Igual que la version "centrada", no usa la derivada analitica sino que la
 * APROXIMA numericamente. La diferencia es la formula: aca usa una
 * diferencia hacia atras de 3 puntos (solo usa f(x), f(x-h) y f(x-2h),
 * nunca f(x+h)):
 *       f'(x) ~ [3f(x) - 4f(x-h) + f(x-2h)] / (2h)
 * en vez de la diferencia centrada [f(x+h)-f(x-h)]/(2h) de la version
 * "centrada". Ambas son de orden O(h^2) (igual de precisas en teoria).
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

double f(double x) {
    return 2 * x + log(x) - sin(3 * x);
}

double df(double x, double h) {
    return (3 * f(x) - 4 * f(x - h) + f(x - 2 * h)) / (2 * h);
}

/*
 * Newton-Raphson modificado (derivada numerica, diferencia hacia atras 3 puntos).
 * Devuelve la raiz por retorno; iteracion, error, error_abs y convergio por puntero.
 */
double newton_raphson_modificado(double x0, double h, double tol, int max_iter, double df_min,
                                  int *iteracion_out, double *error_out, double *error_abs_out,
                                  int *convergio_out) {
    int iteracion;
    double x_viejo, x_nuevo, f_x, df_x, error, error_abs, denominador, f_final;
    int convergio;

    iteracion = 0;
    x_viejo = x0;
    error = INFINITY;       /* Error porcentual aproximado */
    error_abs = INFINITY;   /* Error absoluto aproximado */

    printf("%4s | %14s | %12s | %12s | %12s | %12s\n",
           "Iter", "x", "f(x)", "f_prima", "Error abs", "Error %");
    {
        int k;
        for (k = 0; k < 80; k++) putchar('-');
        putchar('\n');
    }

    /* ------------------------------------------------------------------
     * NOTA - Criterio de corte:
     * Por defecto el while corta usando 'error' (el PORCENTUAL, Ea%),
     * igual que en los demas metodos. Si necesitas cortar por el
     * ABSOLUTO en su lugar:
     *       while (error_abs > tol && iteracion < max_iter) {
     * OJO: 'tol' dejaria de ser porcentaje y pasa a ser una tolerancia
     * en las mismas unidades que 'x'.
     * ------------------------------------------------------------------ */
    while (error > tol && iteracion < max_iter) {
        f_x = f(x_viejo);
        df_x = df(x_viejo, h);

        /* Advertencia 3 (apunte): f'(xi) demasiado pequena (cercana a 0,
         * no solo exactamente 0). Doblemente importante aca por ser
         * derivada aproximada. */
        if (fabs(df_x) < df_min) {
            printf("[X] |f'(x)| = %.2e demasiado pequena en x = %.6f. No se puede continuar.\n",
                   fabs(df_x), x_viejo);
            *iteracion_out = iteracion;
            *error_out = error;
            *error_abs_out = error_abs;
            *convergio_out = 0;
            return 0.0;
        }

        x_nuevo = x_viejo - f_x / df_x;
        iteracion++;

        error_abs = fabs(x_nuevo - x_viejo);
        denominador = fabs(x_nuevo);
        if (denominador != 0.0) {
            error = error_abs / denominador * 100.0;
        } else {
            error = error_abs;
        }

        printf("%4d | %14.8f | %12.4e | %12.4e | %12.4e | %12.4e\n",
               iteracion, x_nuevo, f(x_nuevo), df_x, error_abs, error);

        x_viejo = x_nuevo;
    }

    convergio = (error <= tol);

    /* Advertencia 2 (apunte): verificar al final que f(x_nuevo) ~ 0. */
    if (convergio) {
        f_final = f(x_viejo);
        if (fabs(f_final) > 1e-6) {
            printf("[ADVERTENCIA] El error entre iteraciones bajo de tol, pero f(x) = %.4e no esta tan cerca de 0. Revisar resultado (probar con un 'h' mas chico).\n",
                   f_final);
        }
    }

    *iteracion_out = iteracion;
    *error_out = error;
    *error_abs_out = error_abs;
    *convergio_out = convergio;
    return x_viejo;
}

void calcular_errores(double raiz_aprox, double raiz_exacta) {
    double error_absoluto = fabs(raiz_exacta - raiz_aprox);
    double error_porcentual = fabs(error_absoluto / raiz_exacta) * 100.0;
    printf("Error absoluto exacto: %e\n", error_absoluto);
    printf("Error porcentual exacto: %.8f%%\n", error_porcentual);
}

int main(void) {
    /* Parametros */
    double x0 = 0.5;
    double h = 0.01;
    double tol = 1e-6;   /* tol en % */
    int max_iter = 100;
    double df_min = 1e-12;

    double raiz, error, error_abs;
    int iteraciones, convergio;

    raiz = newton_raphson_modificado(x0, h, tol, max_iter, df_min,
                                      &iteraciones, &error, &error_abs, &convergio);

    if (convergio) {
        printf("\n[OK] Converge a raiz: %.8f en %d iteraciones.\n", raiz, iteraciones);
        printf("Error aproximado (absoluto): %e\n", error_abs);
        printf("Error aproximado (porcentual): %e\n", error);
        printf("Verificacion f(raiz) = %e\n", f(raiz));
    } else {
        printf("\n[X] No converge despues de %d iteraciones.\n", iteraciones);
    }

    /*
    {
        double raiz_exacta = 0.0;
        calcular_errores(raiz, raiz_exacta);
    }
    */

    return 0;
}
