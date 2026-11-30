#include <stdio.h>
#include <math.h>

/* ============================================================================
TRAPECIO MODIFICADO  (el del enunciado)

I ~ SUMA (x_{i+1} - x_i) * f(x_i)  +  1/2 * SUMA (x_{i+1} - x_i) * ( f(x_{i+1}) - f(x_i) )
i = 0..n-1                           i = 0..n-1
^^^^ suma 1                              ^^^^ suma 2

COMO SE USA (se toca SOLO esta parte, de arriba hacia abajo):
VER_DETALLE: 0 = salida corta (datos, resultado y error)
1 = agrega los pasos, la tabla de nodos y el calculo
PASO 1: limites a y b y cantidad de subintervalos n  (se corre una vez por cada n)
PASO 2: la funcion f(x)
PASO 3: integral exacta   (opcional, para calcular el error)
Lo que esta debajo de "NO TOCAR" no se modifica.
============================================================================ */

#define VER_DETALLE 1   /* 0 = salida corta (resultado y error);  1 = agrega pasos, tabla de nodos y calculo */

/* ----- PASO 1: LIMITES Y n ----- */
#define LIM_A  0.0
#define LIM_B  1.0
#define N_SUB  10           /* subintervalos (cualquier entero >= 1) */

/* ----- PASO 2: FUNCION A INTEGRAR ----- */
double f(double x)          /* <<< AQUI VA LA FUNCION >>> */
{
	return 3.0 * x * x + 1.0;
}

/* ----- PASO 3: INTEGRAL EXACTA (opcional) -----
USAR_I_EXACTA 1 si se conoce, 0 si no.
primitiva(x) = F(x) con F' = f.   Integral exacta = F(b) - F(a). */
#define USAR_I_EXACTA 1
double primitiva(double x)
{
	return x * x * x + x;
}

/* ============================================================================
NO TOCAR DE ACA PARA ABAJO
============================================================================ */
#define MAX_TABLA  20        /* hasta este n se imprime la tabla de puntos   */
#define TOL_CERO   1e-12     /* "es cero" para comparaciones                 */
#define ERROR_ALTO 1.0       /* % de error a partir del cual se avisa        */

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

/* Calcula las dos sumas del metodo. Devuelve 1 si pudo, 0 si f no es finita en
algun nodo (en *x_malo queda ese nodo). */
int trapecio_modificado(double a, double b, int n, double *suma1, double *suma2, double *x_malo)
{
	int i;
	double x0, x1, f0, f1;
	
	*suma1 = 0.0;
	*suma2 = 0.0;
	for (i = 0; i < n; i++) {
		x0 = a + i * (b - a) / n;
		x1 = a + (i + 1) * (b - a) / n;
		f0 = f(x0);
		f1 = f(x1);
		if (!es_finito(f0)) { *x_malo = x0; return 0; }
		if (!es_finito(f1)) { *x_malo = x1; return 0; }
		*suma1 += (x1 - x0) * f0;
		*suma2 += (x1 - x0) * (f1 - f0);
	}
	return 1;
}

int main(void)
{
	double a = LIM_A;
	double b = LIM_B;
	int n = N_SUB;
	double h, x, x_malo, s1, s2, I_aprox;
	double I_exacta, e_signado, e_abs, e_porc;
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
	if (n < 1) {
		printf("[X] La cantidad de subintervalos debe ser n >= 1 (n = %d).\n", n);
		return 1;
	}
	if (!trapecio_modificado(a, b, n, &s1, &s2, &x_malo)) {
		printf("[X] f no esta definida o no es finita en el nodo x = %g.\n", x_malo);
		return 1;
	}
	h = (b - a) / n;
	I_aprox = s1 + 0.5 * s2;
	
	/* ---------------- Datos ---------------- */
	printf("==============================================================================\n");
	printf("TRAPECIO MODIFICADO (n = %d)\n", n);
	printf("==============================================================================\n");
	printf("DATOS\n");
	printf("  Integral      : de a = %g hasta b = %g\n", a, b);
	printf("  Subintervalos : n = %d   ->   %d puntos equiespaciados\n", n, n + 1);
	printf("  Paso          : h = (b - a) / n = %g\n", h);
	
	/* ---------------- Pasos ---------------- */
#if VER_DETALLE
	printf("\n==============================================================================\n");
	printf("CALCULO\n");
	printf("==============================================================================\n");
	printf("  Paso 1: h = (b - a) / n = %g\n", h);
	printf("  Paso 2: xi = a + i*h,  i = 0, ..., n\n");
	printf("  Paso 3: se evalua f(xi)\n");
	printf("  Paso 4: Suma 1 = SUMA (x_{i+1} - x_i) * f(x_i)\n");
	printf("  Paso 5: Suma 2 = SUMA (x_{i+1} - x_i) * (f(x_{i+1}) - f(x_i))\n");
	printf("  Paso 6: I ~ Suma 1 + 1/2 * Suma 2\n\n");
	if (n <= MAX_TABLA) {
		printf("  %3s | %12s | %14s\n", "i", "xi", "f(xi)");
		printf("  ------------------------------------------\n");
		for (i = 0; i <= n; i++) {
			x = a + i * h;
			printf("  %3d | %12.6f | %14.6f\n", i, lim6(x), lim6(f(x)));
		}
	} else {
		printf("  n = %d > %d: no se imprime la tabla de nodos.\n", n, MAX_TABLA);
	}
	printf("\n  Suma 1    : SUMA (x_{i+1} - x_i) * f(x_i)                      = %.6f\n", lim6(s1));
	printf("  Suma 2    : SUMA (x_{i+1} - x_i) * (f(x_{i+1}) - f(x_i))       = %.6f\n", lim6(s2));
	printf("  Formula   : I ~ Suma 1 + 1/2 * Suma 2\n");
	printf("  Calculo   : I ~ %.6f + 0.5 * %.6f\n", lim6(s1), lim6(s2));
#else
	(void)x; (void)i;
#endif
	
	/* ---------------- Resultado ---------------- */
	printf("\n  >>> RESULTADO: I ~ %.8f      (Trapecio modificado, n = %d)\n", I_aprox, n);
	
	/* ---------------- Error ---------------- */
	printf("\n==============================================================================\n");
	printf("ERROR\n");
	printf("==============================================================================\n");
	
#if USAR_I_EXACTA
	I_exacta = primitiva(b) - primitiva(a);
	e_signado = I_exacta - I_aprox;     /* e = I_exacta - I_aprox */
	e_abs = fabs(e_signado);
	
	printf("Error exacto (se conoce la integral exacta):\n");
	printf("  Integral exacta         : I_exacta = %.8f\n", I_exacta);
	printf("  Integral aproximada     : I_aprox  = %.8f\n", I_aprox);
	printf("  e = I_exacta - I_aprox  : %+.10f\n", e_signado);
	printf("  |e| (error absoluto)    : %.10f   (%.3e)\n", e_abs, e_abs);
	if (fabs(I_exacta) > TOL_CERO) {
		e_porc = e_abs / fabs(I_exacta) * 100.0;
		printf("  Error porcentual        : %.6f%%\n", e_porc);
		if (e_porc > ERROR_ALTO)
			printf("  [WARNING] Error mayor a %g%%: conviene aumentar n.\n", ERROR_ALTO);
	} else {
		printf("  Error porcentual        : n/d (la integral exacta es 0)\n");
	}
	if (e_abs < 1e-12)
		printf("  Interpretacion          : el metodo dio el valor EXACTO.\n");
	else if (e_signado < 0)
		printf("  Interpretacion          : e < 0 -> SOBREESTIMA la integral.\n");
	else
		printf("  Interpretacion          : e > 0 -> SUBESTIMA la integral.\n");
#else
	printf("Error exacto: no disponible (USAR_I_EXACTA = 0).\n");
	(void)I_exacta; (void)e_signado; (void)e_abs; (void)e_porc;
#endif
	
	return 0;
}
