/* ============================================================================
 * ALTERNATIVAS PARA CALCULAR f'(x) EN NEWTON-RAPHSON
 *
 * xi+1 = xi - f(xi)/f'(xi)  necesita f'(xi). Hay 2 caminos: calcularla a
 * mano (analitica, exacta) o aproximarla numericamente con diferencias
 * finitas (usando un paso pequeno h). Estas son las 6 variantes mas
 * comunes. Para usar cualquiera, reemplazar la funcion df(x) de este
 * archivo por el bloque correspondiente (todas tienen la firma df(x),
 * asi que el resto del codigo no se toca).
 *
 * REGLA GENERAL:
 *   - Mas puntos = mas precision (menor error), pero mas caro (mas
 *     evaluaciones de f por cada calculo de derivada).
 *   - "Hacia adelante"/"hacia atras" (O(h)): rapidas pero poco precisas.
 *   - "Centrada"/3 puntos (O(h^2)): buen balance, eleccion tipica por defecto.
 *   - Si podes derivar f(x) a mano, siempre preferi la ANALITICA (opcion 0):
 *     es exacta, mas rapida, y no depende de elegir un h adecuado (un h
 *     mal elegido -muy grande o muy chico- arruina la aproximacion).
 *
 * ----------------------------------------------------------------------
 * 0) ANALITICA (a mano) -- Exacta, sin h. LA QUE USA ESTE ARCHIVO.
 * double df(double x) {
 *     return ((x+4)-(x+1)) / pow(x+4, 2) - 0.25;
 * }
 *
 * ----------------------------------------------------------------------
 * 1) HACIA ADELANTE (2 puntos) -- O(h), usa f(x) y f(x+h)
 * double df(double x) {
 *     double h = 0.01;
 *     return (f(x + h) - f(x)) / h;
 * }
 *
 * ----------------------------------------------------------------------
 * 2) HACIA ATRAS (2 puntos) -- O(h), usa f(x) y f(x-h)
 *    Util si f(x) no esta definida "hacia adelante".
 * double df(double x) {
 *     double h = 0.01;
 *     return (f(x) - f(x - h)) / h;
 * }
 *
 * ----------------------------------------------------------------------
 * 3) CENTRADA (2 puntos) -- O(h^2), usa f(x+h) y f(x-h)
 *    Mas precisa que 1 y 2. Usada en "Newton-Raphson modificada (centrada)".
 * double df(double x) {
 *     double h = 0.01;
 *     return (f(x + h) - f(x - h)) / (2 * h);
 * }
 *
 * ----------------------------------------------------------------------
 * 4) HACIA ADELANTE (3 puntos) -- O(h^2), usa f(x), f(x+h), f(x+2h)
 * double df(double x) {
 *     double h = 0.01;
 *     return (-3 * f(x) + 4 * f(x + h) - f(x + 2*h)) / (2 * h);
 * }
 *
 * ----------------------------------------------------------------------
 * 5) HACIA ATRAS (3 puntos) -- O(h^2), usa f(x), f(x-h), f(x-2h)
 *    Util si f(x) no esta definida "hacia adelante" (ej: log(x) cerca
 *    de x=0). Usada en "Newton-Raphson modificada (hacia atras 3 puntos)".
 * double df(double x) {
 *     double h = 0.01;
 *     return (3 * f(x) - 4 * f(x - h) + f(x - 2*h)) / (2 * h);
 * }
 *
 * ----------------------------------------------------------------------
 * 6) CENTRADA (5 puntos) -- O(h^4), usa f(x+2h), f(x+h), f(x-h), f(x-2h)
 *    La mas precisa, pero la mas costosa (4 evaluaciones de f por calculo).
 * double df(double x) {
 *     double h = 0.01;
 *     return (-f(x + 2*h) + 8*f(x + h) - 8*f(x - h) + f(x - 2*h)) / (12 * h);
 * }
 *
 * ============================================================================ */
#include <stdio.h>
#include <math.h>

double f(double x) {
    return (x + 1) / (x + 4) - 0.25 * x;
}

double df(double x) {
    return ((x + 4) - (x + 1)) / pow(x + 4, 2) - 0.25;
}

/*
 * Newton-Raphson.
 * Devuelve la raiz por retorno; iteracion, error, error_abs y convergio por puntero.
 * Si |f'(x)| se vuelve demasiado chica, corta y devuelve convergio=0.
 */
double newton_raphson(double x0, double tol, int max_iter, double df_min,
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
     * igual que en los metodos anteriores. Si necesitas cortar por el
     * ABSOLUTO en su lugar:
     *       while (error_abs > tol && iteracion < max_iter) {
     * OJO: 'tol' dejaria de ser porcentaje y pasa a ser una tolerancia
     * en las mismas unidades que 'x'.
     * ------------------------------------------------------------------ */
    while (error > tol && iteracion < max_iter) {
        f_x = f(x_viejo);
        df_x = df(x_viejo);

        /* Advertencia 3 (apunte): f'(xi) demasiado pequena (no solo "== 0",
         * sino "cercana a 0"), porque dividir por un numero casi-cero manda
         * a x_nuevo lejisimos, igual que dividir por exactamente 0. */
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

        printf("%4d | %14.10f | %12.4e | %12.4e | %12.4e | %12.4e\n",  /*CAMBIAR DECIMALES EN TABLA POR SI NECESITAMOS*/
               iteracion, x_nuevo, f(x_nuevo), df_x, error_abs, error);

        x_viejo = x_nuevo;
    }

    convergio = (error <= tol);

    /* Advertencia 2 (apunte): verificar al final que f(x_nuevo) ~ 0, como
     * chequeo de sanidad independiente del criterio de corte del while
     * (el error entre iteraciones puede ser chico sin que la raiz sea
     * realmente buena). */
    if (convergio) {
        f_final = f(x_viejo);
        if (fabs(f_final) > 1e-6) {
            printf("[ADVERTENCIA] El error entre iteraciones bajo de tol, pero f(x) = %.4e no esta tan cerca de 0. Revisar resultado.\n",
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
    double x0 = 1.0;
    double tol = 0.01;   /* tol en % */
    int max_iter = 100;
    double df_min = 1e-12;

    double raiz, error, error_abs;
    int iteraciones, convergio;

    raiz = newton_raphson(x0, tol, max_iter, df_min, &iteraciones, &error, &error_abs, &convergio);

    if (convergio) {
        printf("\n[OK] Converge a raiz: %.10f en %d iteraciones.\n", raiz, iteraciones);
        printf("Error aproximado (absoluto): %e\n", error_abs);
        printf("Error aproximado (porcentual): %e\n", error);
        printf("Verificacion f(raiz) = %e\n", f(raiz));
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
