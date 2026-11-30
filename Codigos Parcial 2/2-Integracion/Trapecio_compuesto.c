#include <stdio.h>
#include <math.h>

/* ============================================================================
TRAPECIO COMPUESTO

COMO SE USA (se toca SOLO esta parte, de arriba hacia abajo):
VER_DETALLE: 0 = salida corta (datos, resultado y error)
1 = agrega los pasos, la tabla de nodos y el calculo
PASO 1: elegir MODO_TABLA        (0 = tengo una funcion, 1 = tengo una tabla)
PASO 2: cargar los datos         (la funcion f  O  la tabla X_TAB / Y_TAB)
PASO 3: integral exacta          (opcional, para calcular el error)
PASO 4: f''(x) para error teorico (opcional)
Lo que esta debajo de "NO TOCAR" no se modifica.
============================================================================ */

#define VER_DETALLE 1   /* 0 = salida corta (resultado y error);  1 = agrega pasos, tabla de nodos y calculo */

/* ----------------------------------------------------------------------------
PASO 1: MODO DE ENTRADA
---------------------------------------------------------------------------- */
#define MODO_TABLA 0        /* 0 = integrar una FUNCION f(x)      1 = integrar una TABLA (xi, yi) */

/* ----------------------------------------------------------------------------
PASO 2: DATOS
---------------------------------------------------------------------------- */
#if MODO_TABLA == 0

/* ----- MODO FUNCION: poner limites, n y la funcion ----- */
#define LIM_A   0.0         /* limite inferior                                   */
#define LIM_B   1.0         /* limite superior                                   */
#define N_SUB   10          /* subintervalos (n = 1 es el trapecio simple)       */

double f(double x)          /* <<< AQUI VA LA FUNCION (lo que se integra) >>>    */
{
	return 3.0 * x * x + 1.0;
}

#else

/* ----- MODO TABLA: puntos equiespaciados, x creciente -----
Cambiar juntos NPUNTOS, X_TAB e Y_TAB. a, b y n salen solos de la tabla. */
#define NPUNTOS 5
static const double X_TAB[NPUNTOS] = { 1.0,      1.25,     1.5,      1.75,     2.0      };
static const double Y_TAB[NPUNTOS] = { 0.559536, 0.658852, 0.851772, 1.037948, 1.130520 };

/* Devuelve el dato de la tabla en ese nodo (el metodo solo evalua en nodos) */
double f(double x)
{
	int i;
	for (i = 0; i < NPUNTOS; i++)
		if (fabs(x - X_TAB[i]) < 1e-9 * (1.0 + fabs(x))) return Y_TAB[i];
	return HUGE_VAL;
}

#endif

/* ----------------------------------------------------------------------------
PASO 3: INTEGRAL EXACTA (opcional) - sirve para los dos modos
USAR_I_EXACTA 1 si se conoce la integral exacta, 0 si no.
primitiva(x) = F(x) con F' = lo que se integra.  Integral exacta = F(b) - F(a).
- MODO FUNCION: F es la primitiva de f.
- MODO TABLA  : F es la primitiva de la funcion que genero los datos
(si la tabla son derivadas f', F es la funcion original f).
---------------------------------------------------------------------------- */
#define USAR_I_EXACTA 1
double primitiva(double x)
{
	return x * x * x + x;
}

/* ----------------------------------------------------------------------------
PASO 4: DERIVADA SEGUNDA (opcional) - solo MODO FUNCION
USAR_F2 1 si se conoce f''(x) (para el error teorico), 0 si no.
---------------------------------------------------------------------------- */
#define USAR_F2 1
double f2(double x)
{
	(void)x;
	return 6.0;
}

/* ----------------------------------------------------------------------------
Opcion de salida (solo se ve con VER_DETALLE 1)
---------------------------------------------------------------------------- */
#define MOSTRAR_CONVERGENCIA 0   /* 1: tabla de error con n = 1, 2, 4, ... (requiere USAR_I_EXACTA, modo funcion) */

/* ============================================================================
NO TOCAR DE ACA PARA ABAJO
============================================================================ */
#define MAX_TABLA  20        /* hasta este n se imprime la tabla de puntos           */
#define N_MUESTRAS 1000      /* puntos para muestrear f'' en [a, b]                  */
#define TOL_CERO   1e-12     /* "es cero" para comparaciones                         */
#define ERROR_ALTO 1.0       /* % de error a partir del cual se avisa                */
#define TOL_ERROR  1e-4      /* error maximo deseado para calcular el n minimo       */
#define N_CONV_MAX 64        /* ultimo n de la tabla de convergencia                 */

/* En modo tabla no hay f'' ni se puede refinar n: esas opciones se apagan */
#if MODO_TABLA
#undef MOSTRAR_CONVERGENCIA
#define MOSTRAR_CONVERGENCIA 0
#undef USAR_F2
#define USAR_F2 0
#endif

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

/* Igual que lim() pero con el umbral de %.6f (solo para mostrar) */
double lim6(double v)
{
	return (fabs(v) < 5e-7) ? 0.0 : v;
}

/* ----------------------------------------------------------------------------
Trapecio compuesto (algoritmo del apunte):
suma = f(a) + f(b);  h = (b-a)/n;
Do i = 1, ..., n-1:  suma = suma + 2*f(a + i*h)
suma = suma * h/2
Devuelve 1 si pudo calcular, 0 si f no es finita en algun nodo interior
(en *x_malo queda ese nodo). En *suma_int queda la suma de f(xi) interiores.
---------------------------------------------------------------------------- */
int trapecio_compuesto(double a, double b, int n, double fa, double fb,
					   double *I, double *suma_int, double *x_malo)
{
	int i;
	double h = (b - a) / n;
	double x, fx;
	
	*suma_int = 0.0;
	for (i = 1; i <= n - 1; i++) {
		x = a + i * h;
		fx = f(x);
		if (!es_finito(fx)) {
			*x_malo = x;
			return 0;
		}
		*suma_int += fx;
	}
	*I = (fa + fb + 2.0 * (*suma_int)) * h / 2.0;
	return 1;
}

#if VER_DETALLE && MOSTRAR_CONVERGENCIA && USAR_I_EXACTA
/* Tabla de convergencia: como baja el error al duplicar n */
void mostrar_convergencia(double a, double b, double I_exacta, double fa, double fb)
{
	int n;
	double I, suma_int, x_malo;
	double e, e_prev = -1.0;
	
	printf("\nCONVERGENCIA: ERROR EXACTO AL DUPLICAR n\n");
	printf("  %5s | %10s | %14s | %12s | %10s | %12s\n", "n", "h", "I", "|e| exacto", "e_ant/e", "|e| * n^2");
	printf("  ------------------------------------------------------------------------------\n");
	for (n = 1; n <= N_CONV_MAX; n *= 2) {
		if (!trapecio_compuesto(a, b, n, fa, fb, &I, &suma_int, &x_malo)) break;
		e = fabs(I_exacta - I);
		if (e_prev > TOL_CERO && e > TOL_CERO)
			printf("  %5d | %10.6f | %14.8f | %12.3e | %10.3f | %12.6f\n",
				   n, (b - a) / n, lim(I), e, e_prev / e, e * n * n);
		else
			printf("  %5d | %10.6f | %14.8f | %12.3e | %10s | %12.6f\n",
				   n, (b - a) / n, lim(I), e, "-", e * n * n);
		e_prev = e;
	}
	printf("  (si el error baja como 1/n^2, e_ant/e tiende a 4 y |e|*n^2 se mantiene constante)\n");
}
#endif

int main(void)
{
#if MODO_TABLA
	double a = 0.0, b = 0.0;    /* salen de la tabla */
	int n = 0;
#else
	double a = LIM_A;
	double b = LIM_B;
	int n = N_SUB;
#endif
	
	double h, fa, fb, fx, x, x_malo;
	double I_aprox, suma_int, suma_total;
	double I_exacta, e_signado, e_abs, e_porc;
	double f2min, f2max, f2abs, v, cota, e_teorico, n_min;
	int i, coef;
	
#if MODO_TABLA
	/* En modo tabla, a, b y n salen de la tabla; se exige x creciente y equiespaciado */
	a = X_TAB[0];
	b = X_TAB[NPUNTOS - 1];
	n = NPUNTOS - 1;
	if (n < 1) {
		printf("[X] La tabla necesita al menos 2 puntos (NPUNTOS = %d).\n", NPUNTOS);
		return 1;
	}
	h = (b - a) / n;
	for (i = 0; i < n; i++) {
		if (X_TAB[i + 1] <= X_TAB[i]) {
			printf("[X] Los xi de la tabla deben ser estrictamente crecientes (x%d = %g, x%d = %g).\n",
				   i, X_TAB[i], i + 1, X_TAB[i + 1]);
			return 1;
		}
		if (fabs((X_TAB[i + 1] - X_TAB[i]) - h) > 1e-9 * (1.0 + fabs(h))) {
			printf("[X] La tabla no es equiespaciada (h = %g, pero x%d - x%d = %g).\n",
				   h, i + 1, i, X_TAB[i + 1] - X_TAB[i]);
			printf("    Este metodo necesita puntos equiespaciados.\n");
			return 1;
		}
	}
#endif
	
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
	fa = f(a);
	fb = f(b);
	if (!es_finito(fa) || !es_finito(fb)) {
		printf("[X] f no esta definida o no es finita en un extremo: f(%g) = %g, f(%g) = %g.\n", a, fa, b, fb);
		return 1;
	}
	if (!trapecio_compuesto(a, b, n, fa, fb, &I_aprox, &suma_int, &x_malo)) {
		printf("[X] f no esta definida o no es finita en el nodo x = %g.\n", x_malo);
		return 1;
	}
	h = (b - a) / n;
	suma_total = fa + fb + 2.0 * suma_int;
	
	/* ---------------- Datos ---------------- */
	printf("==============================================================================\n");
	printf("REGLA DEL TRAPECIO COMPUESTA (n = %d)\n", n);
	printf("==============================================================================\n");
	printf("DATOS\n");
	printf("  Integral      : de a = %g hasta b = %g\n", a, b);
	printf("  Subintervalos : n = %d   ->   %d puntos equiespaciados\n", n, n + 1);
	printf("  Paso          : h = (b - a) / n = %g\n", h);
	if (n == 1)
		printf("  Nota          : n = 1 es la Regla del Trapecio simple.\n");
	
	/* ---------------- Pasos ---------------- */
#if VER_DETALLE
	printf("\n==============================================================================\n");
	printf("CALCULO\n");
	printf("==============================================================================\n");
	printf("  Paso 1: h = (b - a) / n = %g\n", h);
	printf("  Paso 2: xi = a + i*h,  i = 0, ..., n\n");
	printf("  Paso 3: se evalua f(xi)\n");
	printf("  Paso 4: coeficientes: extremos 1, interiores 2\n");
	printf("  Paso 5: I ~ h/2 * suma de coef * f(xi)\n\n");
	if (n <= MAX_TABLA) {
		printf("  %3s | %12s | %14s | %5s | %14s\n", "i", "xi", "f(xi)", "coef", "coef * f(xi)");
		printf("  -----------------------------------------------------------------\n");
		for (i = 0; i <= n; i++) {
			x = a + i * h;
			fx = (i == 0) ? fa : (i == n) ? fb : f(x);
			coef = (i == 0 || i == n) ? 1 : 2;
			printf("  %3d | %12.6f | %14.6f | %5d | %14.6f\n", i, lim(x), lim6(fx), coef, lim6(coef * fx));
		}
		printf("  -----------------------------------------------------------------\n");
		printf("  %3s | %12s | %14s | %5s | %14.6f   <- suma\n", "", "", "", "", lim6(suma_total));
	} else {
		printf("  n = %d > %d: no se imprime la tabla de nodos.\n", n, MAX_TABLA);
		printf("  f(a) = %.6f, f(b) = %.6f, suma de f(xi) interiores = %.6f\n", lim6(fa), lim6(fb), lim6(suma_int));
	}
	printf("\n  Formula   : I ~ h/2 * [ f(a) + f(b) + 2 * suma f(a + i*h) ],  i = 1, ..., n-1\n");
	printf("  Calculo   : I ~ %g/2 * [ %.10f + %.10f + 2 * %.10f ]\n", h, fa, fb, suma_int);
#else
	(void)fx; (void)x; (void)coef; (void)suma_total; (void)i;
#endif
	
	/* ---------------- Resultado ---------------- */
	printf("\n  >>> RESULTADO: I ~ %.10f      (Trapecio compuesto, n = %d)\n", I_aprox, n);
	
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
		printf("  Interpretacion          : el trapecio compuesto dio el valor EXACTO.\n");
	else if (e_signado < 0)
		printf("  Interpretacion          : e < 0 -> SOBREESTIMA la integral.\n");
	else
		printf("  Interpretacion          : e > 0 -> SUBESTIMA la integral.\n");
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
	cota = f2abs * pow(b - a, 3) / (12.0 * n * (double)n);
	
	printf("\nERROR TEORICO:  e = -1/12 * (b-a)^3 / n^2 * f''_prom\n");
	printf("  f'' en [a, b]           : min = %.6f, max = %.6f   (muestreo de %d puntos)\n",
		   lim6(f2min), lim6(f2max), N_MUESTRAS + 1);
	printf("  Cota de |e|             : max|f''| * (b-a)^3 / (12 n^2) = %.6f\n", cota);
	if (f2max - f2min < TOL_CERO) {
		e_teorico = -f2max / 12.0 * pow(b - a, 3) / (n * (double)n);
		printf("  Error teorico (f'' cte) : e = -f''/12 * (b-a)^3 / n^2 = %+.6f\n", lim6(e_teorico));
	}
	if (f2abs < TOL_CERO)
		printf("  Interpretacion          : f'' = 0 en [a, b] -> el metodo es EXACTO para cualquier n.\n");
	else if (f2min >= -TOL_CERO)
		printf("  Interpretacion          : f'' >= 0 en todo [a, b] -> e < 0 -> SOBREESTIMA.\n");
	else if (f2max <= TOL_CERO)
		printf("  Interpretacion          : f'' <= 0 en todo [a, b] -> e > 0 -> SUBESTIMA.\n");
	else
		printf("  Interpretacion          : f'' cambia de signo en [a, b] -> no se puede decidir.\n");
	
	/* n minimo para |e| <= TOL_ERROR:  max|f''|*(b-a)^3/(12 n^2) <= TOL  ->  n >= sqrt(...) */
	if (f2abs >= TOL_CERO) {
		n_min = ceil(sqrt(f2abs * pow(b - a, 3) / (12.0 * TOL_ERROR)));
		if (n_min < 1.0) n_min = 1.0;
		printf("  n minimo (por la cota)  : n = %.0f   para garantizar |e| <= %g\n", n_min, TOL_ERROR);
	}
#else
#if VER_DETALLE
	printf("\nError teorico: no disponible (USAR_F2 = 0).\n");
#endif
	(void)f2min; (void)f2max; (void)f2abs; (void)v; (void)cota; (void)e_teorico; (void)n_min; (void)i;
#endif
	
#if VER_DETALLE && MOSTRAR_CONVERGENCIA && USAR_I_EXACTA
	mostrar_convergencia(a, b, I_exacta, fa, fb);
#endif
	
	return 0;
}
