#include <stdio.h>
#include <math.h>

/* ============================================================================
TRAPECIO SIMPLE   I ~ (f(a) + f(b)) * (b - a) / 2

COMO SE USA (se toca SOLO esta parte, de arriba hacia abajo):
VER_DETALLE: 0 = salida corta (datos, resultado y error)
1 = agrega los pasos, la tabla de puntos y el calculo, y el error teorico
PASO 1: limites a y b
PASO 2: la funcion f(x)
PASO 3: integral exacta   (opcional, para calcular el error)
PASO 4: f''(x)            (opcional, para el error teorico)
Lo que esta debajo de "NO TOCAR" no se modifica.
============================================================================ */

#define VER_DETALLE 1   /* 0 = salida corta (resultado y error);  1 = agrega pasos, tabla de puntos y calculo */

/* ----- PASO 1: LIMITES ----- */
#define LIM_A  1
#define LIM_B  2

/* ----- PASO 2: FUNCION A INTEGRAR ----- */
double f(double x)          /* <<< AQUI VA LA FUNCION >>> */
{
	return -cos(x)+2*x/(x*x+1);
}

/* ----- PASO 3: INTEGRAL EXACTA (opcional) -----
USAR_I_EXACTA 1 si se conoce, 0 si no.
primitiva(x) = F(x) con F' = f.   Integral exacta = F(b) - F(a). */
#define USAR_I_EXACTA 1
double primitiva(double x)
{
	return log(x*x+1)-sin(x);
}

/* ----- PASO 4: DERIVADA SEGUNDA (opcional) -----
USAR_F2 1 si se conoce f''(x) (para el error teorico), 0 si no. */
#define USAR_F2 0
double f2(double x)
{
	(void)x;
	return 2.0;
}

/* ============================================================================
NO TOCAR DE ACA PARA ABAJO
============================================================================ */
#define N_MUESTRAS 1000      /* puntos para muestrear f'' en [a, b]   */
#define TOL_CERO   1e-12     /* "es cero" para comparaciones          */
#define ERROR_ALTO 1.0       /* % de error a partir del cual se avisa */

/* Un valor es finito si no es NaN ni infinito (portable, sin isfinite) */
int es_finito(double v)
{
	return (v == v) && (fabs(v) < 1e300);
}

/* Evita imprimir "-0.000000" cuando un valor es ruido de redondeo (solo para mostrar) */
double lim6(double v)
{
	return (fabs(v) < 5e-7) ? 0.0 : v;
}

/* Regla del trapecio: I ~ (f(a) + f(b)) * (b - a) / 2 */
double regla_trapecio(double a, double b, double fa, double fb)
{
	return (fa + fb) * (b - a) / 2.0;
}

int main(void)
{
	double a = LIM_A;
	double b = LIM_B;
	double fa, fb, I_aprox;
	double I_exacta, e_signado, e_abs, e_porc;
	double f2min, f2max, f2abs, x, v, cota, e_teorico;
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
	fa = f(a);
	fb = f(b);
	if (!es_finito(fa) || !es_finito(fb)) {
		printf("[X] f no esta definida o no es finita en un extremo: f(%g) = %g, f(%g) = %g.\n", a, fa, b, fb);
		return 1;
	}
	I_aprox = regla_trapecio(a, b, fa, fb);
	
	/* ---------------- Datos ---------------- */
	printf("==============================================================================\n");
	printf("REGLA DEL TRAPECIO SIMPLE\n");
	printf("==============================================================================\n");
	printf("DATOS\n");
	printf("  Integral      : de a = %g hasta b = %g\n", a, b);
	printf("  Ancho         : b - a = %g\n", b - a);
	
	/* ---------------- Pasos ---------------- */
#if VER_DETALLE
	printf("\n==============================================================================\n");
	printf("CALCULO\n");
	printf("==============================================================================\n");
	printf("  Paso 1: ancho = b - a = %g\n", b - a);
	printf("  Paso 2: x0 = a,  x1 = b\n");
	printf("  Paso 3: se evalua f(a) y f(b)\n");
	printf("  Paso 4: I ~ (f(a) + f(b)) * (b - a) / 2\n\n");
	printf("  %3s | %12s | %14s\n", "i", "xi", "f(xi)");
	printf("  ------------------------------------\n");
	printf("  %3d | %12.6f | %14.6f   (a)\n", 0, a, lim6(fa));
	printf("  %3d | %12.6f | %14.6f   (b)\n", 1, b, lim6(fb));
	printf("\n  Formula   : I ~ (f(a) + f(b)) * (b - a) / 2\n");
	printf("  Calculo   : I ~ (%.10f + %.10f) * (%g - %g) / 2\n", fa, fb, b, a);
#endif
	
	/* ---------------- Resultado ---------------- */
	printf("\n  >>> RESULTADO: I ~ %.10f      (Trapecio simple)\n", I_aprox);
	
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
			printf("  [WARNING] Error mayor a %g%%: conviene el Trapecio Compuesto (n > 1).\n", ERROR_ALTO);
	} else {
		printf("  Error porcentual        : n/d (la integral exacta es 0)\n");
	}
	if (e_abs < 1e-9)
		printf("  Interpretacion          : el trapecio dio el valor EXACTO.\n");
	else if (e_signado < 0)
		printf("  Interpretacion          : e < 0 -> el trapecio SOBREESTIMA la integral.\n");
	else
		printf("  Interpretacion          : e > 0 -> el trapecio SUBESTIMA la integral.\n");
#else
	printf("Error exacto: no disponible (USAR_I_EXACTA = 0).\n");
	(void)I_exacta; (void)e_signado; (void)e_abs; (void)e_porc;
#endif
	
	/* ---------------- Error teorico ---------------- */
#if USAR_F2
	f2min = f2max = f2(a);
	for (i = 0; i <= N_MUESTRAS; i++) {
		x = a + (b - a) * i / N_MUESTRAS;
		v = f2(x);
		if (v < f2min) f2min = v;
		if (v > f2max) f2max = v;
	}
	f2abs = (fabs(f2min) > fabs(f2max)) ? fabs(f2min) : fabs(f2max);
	cota = f2abs * pow(b - a, 3) / 12.0;
	
	printf("\nERROR TEORICO:  e = -1/12 * f''(rho) * (b-a)^3,  rho en (a, b)\n");
	printf("  f'' en [a, b]           : min = %.6f, max = %.6f   (muestreo de %d puntos)\n",
		   lim6(f2min), lim6(f2max), N_MUESTRAS + 1);
	printf("  Cota de |e|             : max|f''| * (b-a)^3 / 12 = %.6f\n", cota);
	if (f2max - f2min < TOL_CERO) {
		e_teorico = -f2max / 12.0 * pow(b - a, 3);
		printf("  Error teorico (f'' cte) : e = -f''/12 * (b-a)^3 = %+.6f\n", lim6(e_teorico));
	}
	if (f2abs < TOL_CERO)
		printf("  Interpretacion          : f'' = 0 en [a, b] -> el trapecio es EXACTO.\n");
	else if (f2min >= -TOL_CERO)
		printf("  Interpretacion          : f'' >= 0 en todo [a, b] -> e < 0 -> SOBREESTIMA.\n");
	else if (f2max <= TOL_CERO)
		printf("  Interpretacion          : f'' <= 0 en todo [a, b] -> e > 0 -> SUBESTIMA.\n");
	else
		printf("  Interpretacion          : f'' cambia de signo en [a, b] -> no se puede decidir.\n");
#else
#if VER_DETALLE
	printf("\nError teorico: no disponible (USAR_F2 = 0).\n");
#endif
	(void)f2min; (void)f2max; (void)f2abs; (void)x; (void)v; (void)cota; (void)e_teorico; (void)i;
#endif
	
	return 0;
}
