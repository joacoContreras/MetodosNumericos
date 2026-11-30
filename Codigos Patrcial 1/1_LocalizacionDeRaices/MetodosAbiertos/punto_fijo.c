/* ============================================================================
 * METODO DE PUNTO FIJO
  */
#include <stdio.h>
#include <math.h>


double g(double x) {
    return (exp(x) - sin(x)) / 3.0;
}

/*
 * Punto fijo.
 * Devuelve la raiz por retorno; iteracion, error, error_abs y convergio por puntero.
 */
double punto_fijo(double x0, double tol, int max_iter, double h,
                   int *iteracion_out, double *error_out, double *error_abs_out,
                   int *convergio_out) {
    int iteracion;
    double x_viejo, x_nuevo, g_prima, error, error_abs, denominador;
    double gx_nuevo;
    int convergio;

    iteracion = 0;
    x_viejo = x0;
    error = INFINITY;       /* Error porcentual aproximado */
    error_abs = INFINITY;   /* Error absoluto aproximado */

    printf("%4s | %14s | %14s | %10s | %12s | %12s\n",
           "Iter", "x", "g(x)", "g_prima", "Error abs", "Error %");
    {
        int k;
        for (k = 0; k < 78; k++) putchar('-');
        putchar('\n');
    }

    /* ------------------------------------------------------------------
     * NOTA - Criterio de corte:
     * Por defecto el while corta usando 'error' (el PORCENTUAL, Ea%),
     * igual que en biseccion y regla falsa. Si necesitas cortar por el
     * ABSOLUTO en su lugar:
     *       while (error_abs > tol && iteracion < max_iter) {
     * OJO: 'tol' dejaria de ser porcentaje y pasa a ser una tolerancia
     * en las mismas unidades que 'x'.
     * ------------------------------------------------------------------ */
    while (error > tol && iteracion < max_iter) {
        /* Chequeo de convergencia: derivada de g en x_viejo por diferencias
         * finitas. Si |g'(x)| >= 1, el metodo puede divergir (Teorema del
         * Valor Medio: e_{i+1} = g'(c) * e_i). */
        g_prima = (g(x_viejo + h) - g(x_viejo)) / h;
        if (fabs(g_prima) >= 1) {
            printf("[WARNING] |g'(x)| = %.4f >= 1 en x = %.6f -> el metodo puede diverger.\n",
                   fabs(g_prima), x_viejo);
        }

        /* Corte de seguridad: si g(x) se desborda (overflow), no seguimos
         * iterando ni intentamos volver a evaluar g() para la tabla. */
        x_nuevo = g(x_viejo);
        if (isinf(x_nuevo) || isnan(x_nuevo)) {
            printf("[X] El metodo diverge (overflow al evaluar g(x)). Corte de seguridad activado.\n");
            *iteracion_out = iteracion;
            *error_out = error;
            *error_abs_out = error_abs;
            *convergio_out = 0;
            return 0.0;
        }

        iteracion++;

        error_abs = fabs(x_nuevo - x_viejo);
        denominador = fabs(x_nuevo);
        if (denominador != 0.0) {
            error = error_abs / denominador * 100.0;
        } else {
            error = error_abs;
        }

        gx_nuevo = g(x_nuevo);
        if (isinf(gx_nuevo) || isnan(gx_nuevo)) {
            printf("%4d | %14.8f | %14s | %10.4f | %12.4e | %12.4e\n",
                   iteracion, x_nuevo, "overflow", g_prima, error_abs, error);
        } else {
            printf("%4d | %14.8f | %14.8f | %10.4f | %12.4e | %12.4e\n",
                   iteracion, x_nuevo, gx_nuevo, g_prima, error_abs, error);
        }

        x_viejo = x_nuevo;
    }

    convergio = (error <= tol);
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
    double tol = 1e-8;   /* tol en % */
    int max_iter = 30;
    double h = 0.01;

    double raiz, error, error_abs;
    int iteraciones, convergio;

    raiz = punto_fijo(x0, tol, max_iter, h, &iteraciones, &error, &error_abs, &convergio);

    if (convergio) {
        printf("\n[OK] Converge a raiz: %.8f en %d iteraciones.\n", raiz, iteraciones);
        printf("Error aproximado (absoluto): %e\n", error_abs);
        printf("Error aproximado (porcentual): %e\n", error);
    } else {
        printf("\n[X] No converge despues de %d iteraciones.\n", iteraciones);
    }

    /*
    {
        double raiz_exacta = 2.0;
        calcular_errores(raiz, raiz_exacta);
    }
    */

    return 0;
}
