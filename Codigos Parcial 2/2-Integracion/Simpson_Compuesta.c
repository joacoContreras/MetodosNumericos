#include <stdio.h>
#include <math.h>

/* ============================================================================
SIMPSON 1/3 COMPUESTO

COMO SE USA (de arriba hacia abajo, se toca SOLO esta parte):
VER_DETALLE: 0 = salida corta (datos, resultado y error)
1 = agrega los pasos, la tabla de nodos y coeficientes y el calculo
PASO 1: elegir MODO_TABLA        (0 = tengo una funcion, 1 = tengo una tabla)
PASO 2: cargar los datos         (la funcion f  O  la tabla X_TAB / Y_TAB)
PASO 3: integral exacta          (opcional, para calcular el error)
PASO 4: f'''' para error teorico (opcional)
Lo que esta debajo de "NO TOCAR" no se modifica.
============================================================================ */

#define VER_DETALLE 1   /* 0 = salida corta (resultado y error);  1 = agrega pasos, tabla de nodos y calculo */

/* ----------------------------------------------------------------------------
PASO 1: MODO DE ENTRADA
---------------------------------------------------------------------------- */
#define MODO_TABLA 1        /* 0 = integrar una FUNCION f(x)      1 = integrar una TABLA (xi, yi) */

/* ----------------------------------------------------------------------------
PASO 2: DATOS
---------------------------------------------------------------------------- */
#if MODO_TABLA == 0

/* ----- MODO FUNCION: poner limites, n y la funcion ----- */
#define LIM_A   0.0         /* limite inferior                                   */
#define LIM_B   1.0         /* limite superior                                   */
#define N_SUB   4           /* subintervalos: tiene que ser PAR                  */

double f(double x)          /* <<< AQUI VA LA FUNCION (lo que se integra) >>>    */
{
	return exp(x)*sin(x);
}

#else

/* ----- MODO TABLA: puntos equiespaciados, x creciente -----
Cambiar juntos NPUNTOS, X_TAB e Y_TAB. a, b y n salen solos de la tabla. */
#define NPUNTOS 5
static const double X_TAB[NPUNTOS] = {0, 0.25, 0.5, 0.75, 1};
static const double Y_TAB[NPUNTOS] = {0.0000, 0.3166, 0.7905, 1.4433, 2.2873};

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
#define USAR_I_EXACTA 0
double primitiva(double x)
{
	return exp(sqrt(1+x))*log(1+2*x*x);
}

/* ----------------------------------------------------------------------------
PASO 4: DERIVADA CUARTA (opcional) - solo MODO FUNCION
USAR_F4 1 si se conoce f''''(x) (para el error teorico), 0 si no.
---------------------------------------------------------------------------- */
#define USAR_F4 0
double f4(double x)
{
	(void)x;
	return 0.0;
}

/* ----------------------------------------------------------------------------
Opcion de salida
---------------------------------------------------------------------------- */
#define MOSTRAR_CONVERGENCIA 0   /* 1: tabla de error con n = 2, 4, 8, ... (requiere USAR_I_EXACTA, modo funcion) */

/* ============================================================================
NO TOCAR DE ACA PARA ABAJO
============================================================================ */
#define MAX_TABLA  20        /* hasta este n se imprime la tabla de puntos           */
#define N_MUESTRAS 1000      /* puntos para muestrear f'''' en [a, b]                */
#define TOL_CERO   1e-12     /* "es cero" para comparaciones                         */
#define ERROR_ALTO 1.0       /* % de error a partir del cual se avisa                */
#define TOL_ERROR  1e-4      /* error maximo deseado para calcular el n minimo       */
#define N_CONV_MAX 64        /* ultimo n de la tabla de convergencia                 */

/* En modo tabla no hay f'''' ni se puede refinar n: esas opciones se apagan */
#if MODO_TABLA
#undef MOSTRAR_CONVERGENCIA
#define MOSTRAR_CONVERGENCIA 0
#undef USAR_F4
#define USAR_F4 0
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

/* Igual que lim() pero con el umbral de %.6f: evita "-0.000000" cuando |valor| < 5e-7 (solo para mostrar) */
double lim6(double v)
{
	return (fabs(v) < 5e-7) ? 0.0 : v;
}

/* ----------------------------------------------------------------------------
Simpson compuesto (algoritmo del apunte):
h = (b-a)/n;  suma = f(a) + f(b)
Do i = 1, ..., n/2 - 1:  x = a + 2*i*h
suma = suma + 2*f(x) + 4*f(x-h)          (llega hasta xn-2)
suma = h/3 * (suma + 4*f(b-h))
Aca las sumas de indices pares e impares se acumulan por separado para poder
mostrarlas. Devuelve 1 si pudo calcular, 0 si f no es finita en algun nodo
(en *x_malo queda ese nodo).
---------------------------------------------------------------------------- */
int simpson_compuesto(double a, double b, int n, double fa, double fb,
					  double *I, double *suma_impar, double *suma_par, double *x_malo)
{
	int i;
	double h = (b - a) / n;
	double x, f_par, f_impar;
	
	*suma_impar = 0.0;
	*suma_par = 0.0;
	
	for (i = 1; i <= n / 2 - 1; i++) {
		x = a + 2.0 * i * h;
		f_par = f(x);              /* indice par interior:  x_{2i}   */
		f_impar = f(x - h);        /* indice impar:         x_{2i-1} */
		if (!es_finito(f_par))   { *x_malo = x;     return 0; }
		if (!es_finito(f_impar)) { *x_malo = x - h; return 0; }
		*suma_par += f_par;
		*suma_impar += f_impar;
	}
	f_impar = f(b - h);            /* ultimo indice impar:  x_{n-1}  */
	if (!es_finito(f_impar)) { *x_malo = b - h; return 0; }
	*suma_impar += f_impar;
	
	*I = h / 3.0 * (fa + fb + 2.0 * (*suma_par) + 4.0 * (*suma_impar));
	return 1;
}

#if MOSTRAR_CONVERGENCIA && USAR_I_EXACTA
/* Tabla de convergencia: como baja el error al duplicar n */
void mostrar_convergencia(double a, double b, double I_exacta, double fa, double fb)
{
	int n;
	double I, s_imp, s_par, x_malo;
	double e, e_prev = -1.0;
	
	printf("\n==============================================================================\n");
	printf("CONVERGENCIA: ERROR EXACTO AL DUPLICAR n\n");
	printf("==============================================================================\n");
	printf("  %5s | %10s | %14s | %12s | %10s | %12s\n", "n", "h", "I", "|e| exacto", "e_ant/e", "|e| * n^4");
	printf("  ------------------------------------------------------------------------------\n");
	for (n = 2; n <= N_CONV_MAX; n *= 2) {
		if (!simpson_compuesto(a, b, n, fa, fb, &I, &s_imp, &s_par, &x_malo)) break;
		e = fabs(I_exacta - I);
		if (e_prev > TOL_CERO && e > TOL_CERO)
			printf("  %5d | %10.6f | %14.8f | %12.3e | %10.3f | %12.6f\n",
				   n, (b - a) / n, lim(I), e, e_prev / e, e * pow(n, 4));
		else
			printf("  %5d | %10.6f | %14.8f | %12.3e | %10s | %12.6f\n",
				   n, (b - a) / n, lim(I), e, "-", e * pow(n, 4));
		e_prev = e;
	}
	printf("  (si el error baja como 1/n^4, e_ant/e tiende a 16 y |e|*n^4 se mantiene constante;\n");
	printf("   si el error es 0 la funcion es un polinomio de grado <= 3 y Simpson es exacto)\n");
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
	double I_aprox, s_imp, s_par, suma_total;
	double I_exacta, e_signado, e_abs, e_porc;
	double f4min, f4max, f4abs, v, cota, e_teorico, n_min;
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
	if (n < 2) {
		printf("[X] Simpson compuesta necesita n >= 2 y par (n = %d).\n", n);
		return 1;
	}
	if (n % 2 != 0) {
		printf("[X] n = %d es IMPAR. Simpson 1/3 necesita un numero PAR de subintervalos\n", n);
		printf("    (cada parabola usa 2 subintervalos). Usar n = %d o n = %d.\n", n - 1, n + 1);
		return 1;
	}
	fa = f(a);
	fb = f(b);
	if (!es_finito(fa) || !es_finito(fb)) {
		printf("[X] f no esta definida o no es finita en un extremo: f(%g) = %g, f(%g) = %g.\n", a, fa, b, fb);
		return 1;
	}
	if (!simpson_compuesto(a, b, n, fa, fb, &I_aprox, &s_imp, &s_par, &x_malo)) {
		printf("[X] f no esta definida o no es finita en el nodo x = %g.\n", x_malo);
		return 1;
	}
	h = (b - a) / n;
	suma_total = fa + fb + 4.0 * s_imp + 2.0 * s_par;
	
	/* ---------------- Datos ---------------- */
	printf("==============================================================================\n");
	printf("REGLA DE SIMPSON 1/3 COMPUESTA (n = %d)\n", n);
	printf("==============================================================================\n");
	printf("DATOS\n");
	printf("  Integral      : de a = %g hasta b = %g\n", a, b);
	printf("  Subintervalos : n = %d (par)   ->   %d puntos, %d parabolas\n", n, n + 1, n / 2);
	printf("  Paso          : h = (b - a) / n = %g\n", h);
	if (n == 2)
		printf("  Nota          : n = 2 es la Regla de Simpson 1/3 simple.\n");
	
	/* ---------------- Pasos ---------------- */
#if VER_DETALLE
	printf("\n==============================================================================\n");
	printf("CALCULO\n");
	printf("==============================================================================\n");
	printf("  Paso 1: h = (b - a) / n = %g\n", h);
	printf("  Paso 2: xi = a + i*h,  i = 0, ..., n\n");
	printf("  Paso 3: se evalua f(xi)\n");
	printf("  Paso 4: coeficientes: extremos 1, impares 4, pares interiores 2\n");
	printf("  Paso 5: I ~ h/3 * suma de coef * f(xi)\n\n");
	if (n <= MAX_TABLA) {
		printf("  %3s | %12s | %14s | %5s | %14s\n", "i", "xi", "f(xi)", "coef", "coef * f(xi)");
		printf("  -----------------------------------------------------------------\n");
		for (i = 0; i <= n; i++) {
			x = a + i * h;
			fx = (i == 0) ? fa : (i == n) ? fb : f(x);
			coef = (i == 0 || i == n) ? 1 : (i % 2 == 1) ? 4 : 2;
			printf("  %3d | %12.6f | %14.6f | %5d | %14.6f\n", i, lim(x), lim6(fx), coef, lim6(coef * fx));
		}
		printf("  -----------------------------------------------------------------\n");
		printf("  %3s | %12s | %14s | %5s | %14.6f   <- suma\n", "", "", "", "", lim6(suma_total));
	} else {
		printf("  n = %d > %d: no se imprime la tabla de nodos.\n", n, MAX_TABLA);
		printf("  f(a) = %.6f, f(b) = %.6f\n", lim6(fa), lim6(fb));
		printf("  suma f(xi) impares = %.6f, suma f(xi) pares interiores = %.6f\n", lim6(s_imp), lim6(s_par));
	}
	printf("\n  Formula   : I ~ h/3 * [ f(a) + f(b) + 4*suma f(impares) + 2*suma f(pares) ]\n");
	printf("  Calculo   : I ~ %g/3 * [ %.10f + %.10f + 4*%.10f + 2*%.10f ]\n", h, fa, fb, s_imp, s_par);
#else
	(void)fx; (void)x; (void)coef; (void)suma_total; (void)i;
#endif
	
	/* ---------------- Resultado ---------------- */
	printf("\n  >>> RESULTADO: I ~ %.10f      (Simpson 1/3 compuesto, n = %d)\n", I_aprox, n);
	
	/* ---------------- Error exacto ---------------- */
	printf("\n==============================================================================\n");
	printf("ERROR\n");
	printf("==============================================================================\n");
	
#if USAR_I_EXACTA
	I_exacta = 0.9093306736;    /* primitiva(b) - primitiva(a);  // SI TENGO I EXACTA COMO UN NUMERO , REEMPLAZO ACA */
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
			printf("  [WARNING] Error mayor a %g%%: conviene aumentar n (par).\n", ERROR_ALTO);
	} else {
		printf("  Error porcentual        : n/d (la integral exacta es 0)\n");
	}
	if (e_abs < 1e-9)
		printf("  Interpretacion          : Simpson compuesta dio el valor EXACTO.\n");
	else if (e_signado < 0)
		printf("  Interpretacion          : e < 0 -> SOBREESTIMA la integral.\n");
	else
		printf("  Interpretacion          : e > 0 -> SUBESTIMA la integral.\n");
#else
	printf("Error exacto: no disponible (USAR_I_EXACTA = 0, no se conoce la integral exacta).\n");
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
	cota = f4abs * pow(b - a, 5) / (180.0 * pow(n, 4));
	
	printf("\nError teorico (formula estandar, no esta en el apunte): e = -(b-a)^5 / (180 n^4) * f''''_prom\n");
	printf("  f'''' en [a, b]         : min = %.6f, max = %.6f   (muestreo de %d puntos)\n",
		   lim6(f4min), lim6(f4max), N_MUESTRAS + 1);
	printf("  Cota de |e|             : max|f''''| * (b-a)^5 / (180 n^4) = %.6f\n", cota);
	if (f4max - f4min < TOL_CERO && f4abs >= TOL_CERO) {
		e_teorico = -f4max / 180.0 * pow(b - a, 5) / pow(n, 4);
		printf("  Error teorico (cte)     : e = -f''''/180 * (b-a)^5 / n^4 = %+.6f\n", lim6(e_teorico));
	}
	if (f4abs < TOL_CERO)
		printf("  Interpretacion          : f'''' = 0 en [a, b] -> Simpson es EXACTO para cualquier n (grado <= 3).\n");
	else if (f4min >= -TOL_CERO)
		printf("  Interpretacion          : f'''' >= 0 en todo [a, b] -> e < 0 -> SOBREESTIMA.\n");
	else if (f4max <= TOL_CERO)
		printf("  Interpretacion          : f'''' <= 0 en todo [a, b] -> e > 0 -> SUBESTIMA.\n");
	else
		printf("  Interpretacion          : f'''' cambia de signo en [a, b] -> no se puede decidir.\n");
	
	/* n minimo (par) para |e| <= TOL_ERROR:  max|f''''|*(b-a)^5/(180 n^4) <= TOL */
	if (f4abs >= TOL_CERO) {
		n_min = ceil(pow(f4abs * pow(b - a, 5) / (180.0 * TOL_ERROR), 0.25));
		if (n_min < 2.0) n_min = 2.0;
		if (((int)n_min) % 2 != 0) n_min += 1.0;     /* Simpson necesita n par */
		printf("  n minimo (por la cota)  : n = %.0f   para garantizar |e| <= %g   (n par)\n", n_min, TOL_ERROR);
		printf("                            (de max|f''''|*(b-a)^5 / (180 n^4) <= %g)\n", TOL_ERROR);
	}
#else
#if VER_DETALLE
	printf("\nError teorico: no disponible (USAR_F4 = 0, no se definio f'''').\n");
#endif
	(void)f4min; (void)f4max; (void)f4abs; (void)v; (void)cota; (void)e_teorico; (void)n_min;
#endif
	
#if MOSTRAR_CONVERGENCIA && USAR_I_EXACTA
	mostrar_convergencia(a, b, I_exacta, fa, fb);
#endif
	
	return 0;
}
