#include <stdio.h>
#include <math.h>

/* ============================================================================
SIMPSON 1/3 SIMPLE  (una sola parabola: 3 puntos x0, x1 (medio), x2)

COMO SE USA (se toca SOLO esta parte, de arriba hacia abajo):
VER_DETALLE: 0 = salida corta (datos, resultado y error)
1 = agrega los pasos, la tabla de nodos y el calculo
PASO 1: limites a y b
PASO 2: la funcion f(x)
PASO 3: integral exacta   (opcional, para calcular el error)
PASO 4: f''''(x)          (opcional, para el error teorico)
Lo que esta debajo de "NO TOCAR" no se modifica.
============================================================================ */

#define VER_DETALLE 1   /* 0 = salida corta (resultado y error);  1 = agrega pasos, tabla de nodos y calculo */

/* ----- PASO 1: LIMITES DE INTEGRACION ----- */
#define LIM_A  0.0
#define LIM_B  1.0

/* ----- PASO 2: FUNCION A INTEGRAR ----- */
double f(double x)          /* <<< AQUI VA LA FUNCION >>> */
{
	return exp(sqrt(1.0 + x)) * (4.0 * x / (1.0 + 2.0 * x * x)
								 + log(1.0 + 2.0 * x * x) / (2.0 * sqrt(1.0 + x)));
}

/* ----- PASO 3: INTEGRAL EXACTA (opcional) -----
USAR_I_EXACTA 1 si se conoce, 0 si no.
primitiva(x) = F(x) con F' = f.   Integral exacta = F(b) - F(a). */
#define USAR_I_EXACTA 1
double primitiva(double x)
{
	return exp(sqrt(1.0 + x)) * log(1.0 + 2.0 * x * x);
}

/* ----- PASO 4: DERIVADA CUARTA (opcional) -----
USAR_F4 1 si se conoce f''''(x) (error teorico), 0 si no. */
#define USAR_F4 0
double f4(double x)
{
	(void)x;
	return 0.0;
}

/* ============================================================================
NO TOCAR DE ACA PARA ABAJO
============================================================================ */
#define N_MUESTRAS 1000      /* puntos para muestrear f'''' en [a, b]         */
#define TOL_CERO   1e-12     /* "es cero" para comparaciones                  */
#define ERROR_ALTO 1.0       /* % de error a partir del cual se avisa         */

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

/* Igual pero con el umbral de %.6f (solo para mostrar) */
double lim6(double v)
{
	return (fabs(v) < 5e-7) ? 0.0 : v;
}

/* Simpson 1/3:  I ~ h/3 * [ f(x0) + 4*f(x1) + f(x2) ] */
double regla_simpson13(double h, double f0, double f1, double f2)
{
	return h / 3.0 * (f0 + 4.0 * f1 + f2);
}

int main(void)
{
	double a = LIM_A;
	double b = LIM_B;
	double h, x1, f0, f1, f2v, I_aprox;
	double I_exacta, e_signado, e_abs, e_porc;
	double f4min, f4max, f4abs, x, v, cota, e_teorico;
	int i;
	
	/* ---------------- Validaciones ---------------- */
	if (!es_finito(a) || !es_finito(b)) {
		printf("[X] Los limites de integracion deben ser numeros finitos.\n");
		return 1;
	}
	if (a >= b) {
		printf("[X] Se requiere a < b (a = %g, b = %g).\n", a, b);
		return 1;
	}
	h = (b - a) / 2.0;
	x1 = a + h;
	f0 = f(a);
	f1 = f(x1);
	f2v = f(b);
	if (!es_finito(f0) || !es_finito(f2v)) {
		printf("[X] f no esta definida o no es finita en un extremo: f(%g) = %g, f(%g) = %g.\n", a, f0, b, f2v);
		return 1;
	}
	if (!es_finito(f1)) {
		printf("[X] f no esta definida o no es finita en el punto medio: f(%g) = %g.\n", x1, f1);
		return 1;
	}
	I_aprox = regla_simpson13(h, f0, f1, f2v);
	
	/* ---------------- Datos ---------------- */
	printf("==============================================================================\n");
	printf("REGLA DE SIMPSON 1/3 SIMPLE\n");
	printf("==============================================================================\n");
	printf("DATOS\n");
	printf("  Integral      : de a = %g hasta b = %g\n", a, b);
	printf("  Paso          : h = (b - a) / 2 = %g\n", h);
	printf("  Punto medio   : x1 = a + h = %g\n", x1);
	
	/* ---------------- Pasos ---------------- */
#if VER_DETALLE
	printf("\n==============================================================================\n");
	printf("CALCULO\n");
	printf("==============================================================================\n");
	printf("  Paso 1: h = (b - a) / 2 = %g\n", h);
	printf("  Paso 2: x0 = a,  x1 = a + h,  x2 = b\n");
	printf("  Paso 3: se evalua f(x0), f(x1), f(x2)\n");
	printf("  Paso 4: coeficientes 1, 4, 1\n");
	printf("  Paso 5: I ~ h/3 * suma de coef * f(xi)\n\n");
	printf("  %3s | %12s | %14s | %5s | %14s\n", "i", "xi", "f(xi)", "coef", "coef * f(xi)");
	printf("  -----------------------------------------------------------------\n");
	printf("  %3d | %12.6f | %14.6f | %5d | %14.6f\n", 0, a, lim6(f0), 1, lim6(f0));
	printf("  %3d | %12.6f | %14.6f | %5d | %14.6f\n", 1, lim(x1), lim6(f1), 4, lim6(4.0 * f1));
	printf("  %3d | %12.6f | %14.6f | %5d | %14.6f\n", 2, b, lim6(f2v), 1, lim6(f2v));
	printf("  -----------------------------------------------------------------\n");
	printf("  %3s | %12s | %14s | %5s | %14.6f   <- suma\n", "", "", "", "", lim6(f0 + 4.0 * f1 + f2v));
	printf("\n  Formula   : I ~ h/3 * [ f(x0) + 4*f(x1) + f(x2) ]\n");
	printf("  Calculo   : I ~ %g/3 * [ %.10f + 4*%.10f + %.10f ]\n", h, f0, f1, f2v);
#endif
	
	/* ---------------- Resultado ---------------- */
	printf("\n  >>> RESULTADO: I ~ %.10f      (Simpson 1/3 simple)\n", I_aprox);
	
	/* ---------------- Error ---------------- */
	printf("\n==============================================================================\n");
	printf("ERROR\n");
	printf("==============================================================================\n");
	
#if USAR_I_EXACTA
	I_exacta = primitiva(b) - primitiva(a);
	e_signado = I_exacta - I_aprox;     /* e = I_exacta - I_aprox */
	e_abs = fabs(e_signado);
	
	printf("Error exacto (se conoce la integral exacta):\n");
	printf("  Integral exacta         : I_exacta = %.10f\n", I_exacta);
	printf("  Integral aproximada     : I_aprox  = %.10f\n", I_aprox);
	printf("  e = I_exacta - I_aprox  : %+.10f   (|e| = %.10f)\n", e_signado, e_abs);
	if (fabs(I_exacta) > TOL_CERO) {
		e_porc = e_abs / fabs(I_exacta) * 100.0;
		printf("  Error porcentual        : %.4f%%\n", e_porc);
		if (e_porc > ERROR_ALTO)
			printf("  [WARNING] Error mayor a %g%%: conviene Simpson compuesto (n par).\n", ERROR_ALTO);
	} else {
		printf("  Error porcentual        : n/d (la integral exacta es 0)\n");
	}
	if (e_abs < 1e-9)
		printf("  Interpretacion          : Simpson 1/3 dio el valor EXACTO.\n");
	else if (e_signado < 0)
		printf("  Interpretacion          : e < 0 -> SOBREESTIMA la integral.\n");
	else
		printf("  Interpretacion          : e > 0 -> SUBESTIMA la integral.\n");
#else
	printf("Error exacto: no disponible (USAR_I_EXACTA = 0).\n");
	(void)I_exacta; (void)e_signado; (void)e_abs; (void)e_porc;
#endif
	
	/* ---------------- Error teorico ---------------- */
#if USAR_F4
	f4min = f4max = f4(a);
	for (i = 0; i <= N_MUESTRAS; i++) {
		x = a + (b - a) * i / N_MUESTRAS;
		v = f4(x);
		if (v < f4min) f4min = v;
		if (v > f4max) f4max = v;
	}
	f4abs = (fabs(f4min) > fabs(f4max)) ? fabs(f4min) : fabs(f4max);
	cota = f4abs * pow(h, 5) / 90.0;
	
	printf("\nError teorico: e = -1/90 * h^5 * f''''(xi)\n");
	printf("  f'''' en [a, b]         : min = %.6f, max = %.6f   (muestreo de %d puntos)\n",
		   lim6(f4min), lim6(f4max), N_MUESTRAS + 1);
	printf("  Cota de |e|             : max|f''''| * h^5 / 90 = %.6f\n", cota);
	if (f4max - f4min < TOL_CERO && f4abs >= TOL_CERO) {
		e_teorico = -f4max / 90.0 * pow(h, 5);
		printf("  Error teorico (cte)     : e = -f''''/90 * h^5 = %+.6f\n", lim6(e_teorico));
	}
	if (f4abs < TOL_CERO)
		printf("  Interpretacion          : f'''' = 0 en [a, b] -> Simpson 1/3 es EXACTO (grado <= 3).\n");
	else if (f4min >= -TOL_CERO)
		printf("  Interpretacion          : f'''' >= 0 en todo [a, b] -> e < 0 -> SOBREESTIMA.\n");
	else if (f4max <= TOL_CERO)
		printf("  Interpretacion          : f'''' <= 0 en todo [a, b] -> e > 0 -> SUBESTIMA.\n");
	else
		printf("  Interpretacion          : f'''' cambia de signo en [a, b] -> no se puede decidir.\n");
#else
#if VER_DETALLE
	printf("\nError teorico: no disponible (USAR_F4 = 0).\n");
#endif
	(void)f4min; (void)f4max; (void)f4abs; (void)x; (void)v; (void)cota; (void)e_teorico; (void)i;
#endif
	
	return 0;
}
