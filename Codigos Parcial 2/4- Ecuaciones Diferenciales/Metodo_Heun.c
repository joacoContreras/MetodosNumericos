#include <stdio.h>
#include <math.h>

/* METODO DE HEUN (EDO de primer orden)   -   gcc heun.c -o heun -lm */

#define VER_DETALLE 0     /* 0 = salida corta;  1 = agrega el detalle de cada paso y la tabla de convergencia */
#define DAR_H 0           /* 0 = el enunciado da n (cantidad de pasos);  1 = el enunciado da h */

/* ============================================================================
ECUACION DEL EJERCICIO  (cambiar f, y si se quiere yexacta, juntas)

Ejemplo activo (el mismo del Euler, para comparar):  dy/dx = -2xy,  y(0) = 1
[0, 1] con h = 0.2 (n = 5);  solucion exacta y = e^(-x^2)
Euler daba y(1) = 0.399383 (error 0.0315);  Heun da y(1) = 0.372188 (error 0.0043)
============================================================================ */

double f(double x, double y)
{
	return -2.0 * x * y;
}

/* Opcional: solucion exacta y(x), para conocer el error global exacto.
Poner USAR_EXACTA en 0 si no se conoce. */
#define USAR_EXACTA 1
double yexacta(double x)
{
	return exp(-x * x);
}

/* ----------------------------------------------------------------------------
Parametros del calculo
---------------------------------------------------------------------------- */
#define MAX_N        1000      /* maximo de pasos que se guardan             */
#define FILAS_TABLA  25        /* filas maximas que se muestran en la tabla  */
#define N_REFINA     5         /* veces que se divide h a la mitad (tabla)   */
#define MAX_PASOS_REF 10000000 /* tope de pasos en la tabla de convergencia  */
#define TOL_CERO     1e-12     /* "es cero" para comparaciones               */
#define ERROR_ALTO   1.0       /* % de error a partir del cual se avisa      */

/* Un valor es finito si no es NaN ni infinito (portable, sin isfinite) */
int es_finito(double v)
{
	return (v == v) && (fabs(v) < 1e300);
}

/* Evita imprimir "-0.000000" cuando un valor es ruido de redondeo (solo para mostrar) */
double lim(double v)
{
	return (fabs(v) < 1e-12) ? 0.0 : v;
}

/* Igual que lim() pero con el umbral de %.6f: evita "-0.000000" cuando |valor| < 5e-7 (solo para mostrar) */
double lim6(double v)
{
	return (fabs(v) < 5e-7) ? 0.0 : v;
}

/* Heun hasta xf con n pasos, SIN guardar nada (tabla de convergencia).
Devuelve 0 si algun valor deja de ser finito. */
int heun_final(double x0, double xf, double y0, int n, double *yfin)
{
	double h = (xf - x0) / n, x = x0, y = y0, k1, yt, k2;
	int i;
	for (i = 0; i < n; i++) {
		k1 = f(x, y);
		yt = y + h * k1;
		k2 = f(x0 + (i + 1) * h, yt);
		y = y + h * (k1 + k2) / 2.0;
		x = x0 + (i + 1) * h;
		if (!es_finito(y)) return 0;
	}
	*yfin = y;
	return 1;
}

int main(void)
{
	/* ---------------- Parametros ---------------- */
	double x0 = 0.0;         /* x inicial                         */
	double xf = 1.0;         /* x final                           */
	double y0 = 1.0;         /* dato inicial  y(x0) = y0          */
	int n = 5;               /* DAR_H 0: cantidad de pasos (h = (xf-x0)/n) */
	double h_dado = 0.2;     /* DAR_H 1: paso h dado (n = (xf-x0)/h)       */
	/* -------------------------------------------- */
	
	static double xs[MAX_N + 1], ys[MAX_N + 1];
	static double k1s[MAX_N + 1], yts[MAX_N + 1], k2s[MAX_N + 1];
	double ye, kk1, kk2, e_loc;
	double h, e, yex, y_aprox, v_exacta, e_porc;
	double yprev, yact, ratio, errprev, erract, dif, y_mitad;
	int i, paso_tabla, nn, k, tiene_prev;
	
#if DAR_H
	/* h dado: n = (xf - x0)/h, redondeado (evita errores como 2.9999999 -> 2) */
	if (!es_finito(h_dado) || h_dado <= 0.0) {
		printf("[X] h debe ser un numero finito mayor que 0 (h = %g).\n", h_dado);
		return 1;
	}
	if (x0 < xf && (xf - x0) / h_dado > MAX_N + 0.5) {
		printf("[X] Con h = %g harian falta mas de %d pasos.\n", h_dado, MAX_N);
		return 1;
	}
	n = (int)floor((xf - x0) / h_dado + 0.5);
	if (n >= 1 && fabs(n * h_dado - (xf - x0)) > 1e-9 * (1.0 + fabs(xf - x0))) {
		printf("[X] h = %g no divide exacto al intervalo [%g, %g]: (xf - x0)/h = %g no es entero.\n",
			   h_dado, x0, xf, (xf - x0) / h_dado);
		return 1;
	}
#else
	(void)h_dado;
#endif
	
	/* ---------------- Validaciones ---------------- */
	if (!es_finito(x0) || !es_finito(xf) || !es_finito(y0)) {
		printf("[X] x0, xf e y0 deben ser numeros finitos.\n");
		return 1;
	}
	if (x0 >= xf) {
		printf("[X] Se requiere x0 < xf (x0 = %g, xf = %g).\n", x0, xf);
		return 1;
	}
	if (n < 1 || n > MAX_N) {
		printf("[X] n debe estar entre 1 y %d (n = %d).\n", MAX_N, n);
		return 1;
	}
	
	h = (xf - x0) / n;
	
	/* ---------------- Calculo ---------------- */
	xs[0] = x0;
	ys[0] = y0;
	for (i = 0; i < n; i++) {
		xs[i + 1] = x0 + (i + 1) * h;
		k1s[i] = f(xs[i], ys[i]);
		if (!es_finito(k1s[i])) {
			printf("[X] f(x, y) no es finita en x%d = %g, y%d = %g (f = %g). El metodo se detiene.\n",
				   i, xs[i], i, ys[i], k1s[i]);
			return 1;
		}
		yts[i] = ys[i] + h * k1s[i];                 /* predictor (Euler)   */
		k2s[i] = f(xs[i + 1], yts[i]);
		if (!es_finito(k2s[i])) {
			printf("[X] f(x, y) no es finita en el predictor: x%d = %g, yt = %g (f = %g). El metodo se detiene.\n",
				   i + 1, xs[i + 1], yts[i], k2s[i]);
			return 1;
		}
		ys[i + 1] = ys[i] + h * (k1s[i] + k2s[i]) / 2.0;     /* corrector (Heun) */
		if (!es_finito(ys[i + 1])) {
			printf("[X] La solucion deja de ser finita en x%d = %g (y = %g).\n", i + 1, xs[i + 1], ys[i + 1]);
			printf("    Probar con un h mas chico (n mas grande): el metodo puede ser inestable.\n");
			return 1;
		}
	}
	y_aprox = ys[n];
	
	/* ---------------- Datos ---------------- */
	printf("==============================================================================\n");
	printf("METODO DE HEUN (EDO de primer orden)\n");
	printf("==============================================================================\n");
	printf("DATOS\n");
	printf("  Dato inicial   : y(%g) = %g\n", x0, y0);
	printf("  Intervalo      : [x0, xf] = [%g, %g]\n", x0, xf);
	printf("  Pasos          : n = %d      Paso: h = (xf - x0)/n = %g\n", n, h);
	printf("  Predictor      : yt     = yi + h * f(xi, yi)\n");
	printf("  Corrector      : y(i+1) = yi + h * [ f(xi, yi) + f(x(i+1), yt) ] / 2\n");
	
	/* ---------------- Detalle de cada paso ---------------- */
#if VER_DETALLE
	paso_tabla = 1;
	if (n > FILAS_TABLA) paso_tabla = (n + FILAS_TABLA - 2) / (FILAS_TABLA - 1);
	printf("\nDETALLE DE CADA PASO (de xi a x(i+1))\n");
	printf("  %3s | %9s | %11s | %11s | %9s | %12s | %11s",
		   "i", "xi", "f(xi,yi)", "yt", "x(i+1)", "f(x(i+1),yt)", "pend. prom.");
#if USAR_EXACTA
	printf(" | %12s", "e local");
#endif
	printf("\n");
	printf("  ------------------------------------------------------------------------------------------\n");
	for (i = 0; i < n; i++) {
		if (i % paso_tabla != 0 && i != n - 1) continue;
		printf("  %3d | %9.5f | %11.6f | %11.6f | %9.5f | %12.6f | %11.6f",
			   i, lim(xs[i]), lim6(k1s[i]), lim6(yts[i]), lim(xs[i + 1]), lim6(k2s[i]), lim6((k1s[i] + k2s[i]) / 2.0));
#if USAR_EXACTA
		/* error local: un paso de Heun partiendo del valor EXACTO de xi, contra el exacto de x(i+1) */
		ye = yexacta(xs[i]);
		kk1 = f(xs[i], ye);
		kk2 = f(xs[i + 1], ye + h * kk1);
		e_loc = yexacta(xs[i + 1]) - (ye + h * (kk1 + kk2) / 2.0);
		if (es_finito(e_loc)) printf(" | %+12.6f", lim6(e_loc));
		else                  printf(" | %12s", "n/d");
#endif
		printf("\n");
	}
#if USAR_EXACTA
	printf("  e local = y_exacta(x(i+1)) - [un paso de Heun desde y_exacta(xi)]   (error de UN paso)\n");
#else
	(void)ye; (void)kk1; (void)kk2; (void)e_loc;
#endif
	if (paso_tabla > 1)
		printf("  (n = %d: se muestra 1 de cada %d pasos y el ultimo.)\n", n, paso_tabla);
#endif
	
	/* ---------------- Tabla de iteraciones ---------------- */
	paso_tabla = 1;
	if (n + 1 > FILAS_TABLA) paso_tabla = (n + FILAS_TABLA - 2) / (FILAS_TABLA - 1);
	printf("\nITERACIONES\n");
	printf("  %3s | %9s | %13s", "i", "xi", "yi");
#if USAR_EXACTA
	printf(" | %13s | %13s", "y exacta", "e=exacta-yi");
#endif
	printf("\n");
	printf("  ------------------------------------------------------------------------------\n");
	for (i = 0; i <= n; i++) {
		if (i % paso_tabla != 0 && i != n) continue;
		printf("  %3d | %9.5f | %13.10f", i, lim(xs[i]), ys[i]);
#if USAR_EXACTA
		yex = yexacta(xs[i]);
		if (es_finito(yex)) printf(" | %13.10f | %+13.10f", yex, yex - ys[i]);
		else                printf(" | %13s | %13s", "n/d", "n/d");
#endif
		printf("\n");
	}
	if (paso_tabla > 1)
		printf("  (n = %d: se muestra 1 de cada %d filas y la ultima.)\n", n, paso_tabla);
	
	/* ---------------- Resultado ---------------- */
	printf("\n==============================================================================\n");
	printf("RESULTADO\n");
	printf("==============================================================================\n");
	printf("  >>> RESULTADO: y(%g) ~ %.10f      (con n = %d pasos, h = %g)\n", xf, y_aprox, n, h);
	/* Aviso de inestabilidad: si con h/2 el resultado cambia mas de la mitad, h es demasiado grande */
	if (!heun_final(x0, xf, y0, 2 * n, &y_mitad))
		printf("  [WARNING] Con h/2 la solucion deja de ser finita: h es demasiado grande (posible inestabilidad).\n");
	else if (fabs(y_mitad - y_aprox) > TOL_CERO &&
			 fabs(y_mitad - y_aprox) > 0.5 * ((fabs(y_aprox) > fabs(y_mitad)) ? fabs(y_aprox) : fabs(y_mitad)))
		printf("  [WARNING] y(%g) con h y con h/2 difieren mas del 50%% (%g y %g): h es demasiado grande (posible inestabilidad).\n",
			   xf, y_aprox, y_mitad);
	
	/* ---------------- Error ---------------- */
	printf("\n==============================================================================\n");
	printf("ERROR\n");
	printf("==============================================================================\n");
#if USAR_EXACTA
	v_exacta = yexacta(xf);
	if (!es_finito(v_exacta)) {
		printf("Error exacto: no disponible (la solucion exacta no es finita en xf).\n");
	} else {
		e = v_exacta - y_aprox;
		printf("Error exacto en xf = %g (se conoce la solucion exacta):\n", xf);
		printf("  Valor exacto            : y_exacta(%g) = %.10f\n", xf, v_exacta);
		printf("  Valor aproximado        : y_aprox(%g)  = %.10f\n", xf, y_aprox);
		printf("  e = y_exacta - y_aprox  : %+.10f   (|e| = %.10f)\n", e, fabs(e));
		if (fabs(v_exacta) > TOL_CERO) {
			e_porc = fabs(e) / fabs(v_exacta) * 100.0;
			printf("  Error porcentual        : %.4f%%\n", e_porc);
			if (e_porc > ERROR_ALTO)
				printf("  [WARNING] Error mayor a %g%%: conviene un h mas chico (n mas grande) o un metodo de mayor orden.\n", ERROR_ALTO);
		} else {
			printf("  Error porcentual        : n/d (el valor exacto es 0)\n");
		}
		if (fabs(e) < 1e-9)
			printf("  Interpretacion          : Heun dio el valor EXACTO.\n");
		else if (e > 0)
			printf("  Interpretacion          : e > 0 -> Heun SUBESTIMA la solucion.\n");
		else
			printf("  Interpretacion          : e < 0 -> Heun SOBREESTIMA la solucion.\n");
		
	}
#else
	printf("Error exacto: no disponible (USAR_EXACTA = 0, no se conoce la solucion exacta).\n");
	printf("  Con VER_DETALLE 1 se estima el error con la columna Dif de la tabla de convergencia.\n");
	(void)v_exacta; (void)e; (void)e_porc; (void)yex;
#endif
	printf("\nError de truncamiento (apunte): local O(h^3) por paso;  global O(h^2) al llegar a xf.\n");
	
	/* ---------------- Convergencia ---------------- */
#if VER_DETALLE
	printf("\n==============================================================================\n");
	printf("CONVERGENCIA (se divide h a la mitad en cada fila)\n");
	printf("==============================================================================\n");
	printf("  Dif = |y(h) - y(h/2)| sirve de estimacion del error aun sin conocer la solucion exacta.\n");
	printf("  %7s | %11s | %14s", "n", "h", "y(xf)");
#if USAR_EXACTA
	printf(" | %12s | %6s", "|e| exacto", "coc.");
#endif
	printf(" | %12s\n", "Dif");
	printf("  ------------------------------------------------------------------------------\n");
	tiene_prev = 0;
	yprev = 0.0;
	errprev = 0.0;
	nn = n;
	for (k = 0; k <= N_REFINA; k++) {
		if (nn > MAX_PASOS_REF) {
			printf("  (se corta: n supera %d pasos)\n", MAX_PASOS_REF);
			break;
		}
		if (!heun_final(x0, xf, y0, nn, &yact)) {
			printf("  %7d | %11.6f | %14s\n", nn, (xf - x0) / nn, "no finito");
			tiene_prev = 0;
			nn *= 2;
			continue;
		}
		printf("  %7d | %11.6f | %14.6f", nn, (xf - x0) / nn, lim6(yact));
#if USAR_EXACTA
		if (es_finito(yexacta(xf))) {
			erract = fabs(yexacta(xf) - yact);
			ratio = (tiene_prev && erract > TOL_CERO) ? errprev / erract : 0.0;
			if (tiene_prev && erract > TOL_CERO)
				printf(" | %12.8f | %6.2f", erract, ratio);
			else
				printf(" | %12.8f | %6s", erract, "-");
			errprev = erract;
		} else {
			printf(" | %12s | %6s", "n/d", "-");
		}
#endif
		if (tiene_prev) {
			dif = fabs(yprev - yact);
			printf(" | %12.8f", dif);
		} else {
			printf(" | %12s", "-");
		}
		printf("\n");
		yprev = yact;
		tiene_prev = 1;
		nn *= 2;
	}
#if USAR_EXACTA
	printf("  coc. = |e(h)| / |e(h/2)| ~ 4  -> error global de orden h^2 (Heun).\n");
#else
	(void)ratio; (void)errprev; (void)erract;
#endif
#else
	(void)ye; (void)kk1; (void)kk2; (void)e_loc;
	(void)yprev; (void)yact; (void)ratio; (void)errprev; (void)erract; (void)dif;
	(void)nn; (void)k; (void)tiene_prev;
#endif
	
	return 0;
}
