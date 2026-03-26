#include <locale.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <float.h>

#define MAX_ELEMENTS 1000000

/* --- Структура данных --- */
struct Result {
	double value;

	double direct_sum;
	double reverse_sum;
	double kahan_sum;

	double direct_time;
	double reverse_time;
	double kahan_time;

	double direct_error;
	double reverse_error;
	double kahan_error;

	double (*value_func)(double);
	double (*next_value)(double, double, long);
};

/* --- Основные функции --- */
double sin_next(double t, double x, long n);
double cos_next(double t, double x, long n);
double exp_next(double t, double x, long n);
double ln_next(double t, double x, long n);

double sum_direct(double first, double x, double (*next)(double, double, long), double* time);
double sum_reverse(double first, double x, double (*next)(double, double, long), double* time);
double sum_kahan(double first, double x, double (*next)(double, double, long), double* time);


struct Result result(double x, double first, double (*next)(double, double, long), double (*math_func)(double));
void print_result(struct Result r);
void run_all(double x);


/* --- Функции перехода --- */
double sin_next(double t, double x, long n) {
	return (-t * x * x) / ((2 * n + 2) * (2 * n + 3));
}

double cos_next(double t, double x, long n) {
	return (-t * x * x) / ((2 * n + 1) * (2 * n + 2));
}

double exp_next(double t, double x, long n) {
	return (t * x) / (n + 1);
}

double ln_next(double t, double x, long n) {
	return (-t * (x-1) * n) / (n + 1);
}


/* --- Функция прямого суммирования --- */
double sum_direct(double first, double x, double (*next)(double, double, long), double* time) {

	clock_t start_time = clock();
	double sum = 0.0;

	double temp = first;

	for (long i = 0; i < MAX_ELEMENTS; i++) {
		if (isinf(temp) || isnan(temp)) {
			break;
		}

		if (fabs(temp) > DBL_MAX - fabs(sum)) {
			break;
		}

		sum += temp;
		temp = next(temp, x, i);
	}

	clock_t end_time = clock();
	*time = (double)(end_time - start_time) / CLOCKS_PER_SEC;

	return sum;
}

/* --- Функция обратного суммирования --- */
double sum_reverse(double first, double x, double (*next)(double, double, long), double* time) {
	clock_t start_time = clock();

	double sum = 0.0;


	double* list_elements = (double*)malloc(MAX_ELEMENTS * sizeof(double));
	double temp = first;
	long actual_alements = 0;

	for (long i = 0; i < MAX_ELEMENTS; i++) {
		if (isinf(temp) || isnan(temp)) {
			break;
		}

		list_elements[i] = temp;
		actual_alements++;
		temp = next(temp, x, i);
	}

	for (long i = actual_alements-1; i >= 0; i--) {

		double temp_list = list_elements[i];

		if (fabs(sum) > DBL_MAX - fabs(temp_list)) {
			break;
		}

		sum += temp_list;
	}

	clock_t end_time = clock();
	*time = (double)(end_time - start_time) / CLOCKS_PER_SEC;

	free(list_elements);

	return sum;
}
/* --- Алгоритм Кэхана (сложное суммирование) --- */
double sum_kahan(double first, double x, double (*next)(double, double, long), double* time) {

	clock_t start_time = clock();

	double sum = 0.0;
	double loss = 0.0;
	double temp = first;

	for (long i = 0; i < MAX_ELEMENTS; i++) {
		if (isinf(temp) || isnan(temp)) {
			break;
		}

		double corrected_temp = temp - loss;
		double new_sum = sum + corrected_temp;
		loss = (new_sum - sum) - corrected_temp;
		sum = new_sum;

		temp = next(temp, x, i);
	}

	clock_t end_time = clock();
	*time = (double)(end_time - start_time) / CLOCKS_PER_SEC;

	return sum;
}


/* --- Заполнение структуры --- */
struct Result result(double x, double first, double (*next)(double, double, long), double (*math_func)(double)) {
	struct Result r = { 0 };

	r.value = math_func(x);
	r.next_value = next;

	r.direct_sum = sum_direct(first, x, next, &r.direct_time);
	r.direct_error = fabs(r.direct_sum - r.value);

	r.reverse_sum = sum_reverse(first, x, next, &r.reverse_time);
	r.reverse_error = fabs(r.reverse_sum - r.value);

	r.kahan_sum = sum_kahan(first, x, next, &r.kahan_time);
	r.kahan_error = fabs(r.kahan_sum - r.value);

	return r;
}



/* --- Вывод результатов --- */
void print_result(const struct Result *r) {
	printf("----------------------------------------\n");
	printf("Точное значение: %15.10lf\n", r->value);
	printf("----------------------------------------\n");
	printf("Сумма (прямой порядок):   %15.10lf\n", r->direct_sum);
	printf("Сумма (обратный порядок): %15.10lf\n", r->reverse_sum);
	printf("Сумма (метод Кэхэна):     %15.10lf\n", r->kahan_sum);
	printf("----------------------------------------\n");
	printf("Погрешность (прямой):     %10.5e\n", r->direct_error);
	printf("Погрешность (обратный):   %10.5e\n", r->reverse_error);
	printf("Погрешность (Кэхэн):      %10.5e\n", r->kahan_error);
	printf("----------------------------------------\n");
	printf("Время (прямой):   %15.10lf сек\n", r->direct_time);
	printf("Время (обратный): %15.10lf сек\n", r->reverse_time);
	printf("Время (Кэхэн):    %15.10lf сек\n", r->kahan_time);
	printf("\n");
}


/* --- Функция запуска всех основных функций --- */
void run_all(double x) {
	struct Result sin_result, cos_result, exp_result, ln_result;

	printf("\n --- Вычисления для значения <X> = %f --- \n", x);

	printf("\n --- SIN(X) --- \n");
	sin_result = result(x, x, sin_next, sin);
	print_result(&sin_result);

	printf("\n --- COS(X) --- \n");
	cos_result = result(x, 1.0, cos_next, cos);
	print_result(&cos_result);

	printf("\n --- EXP(X) --- \n");
	exp_result = result(x, 1.0, exp_next, exp);
	print_result(&exp_result);

	if (x > 0.0) {
		printf("\n --- LN(X) --- \n");
		ln_result = result(x, x - 1.0, ln_next, log);
		print_result(&ln_result);
	}
	else {
		printf("\n --- LN(X) --- \n");
		printf("\n Вычисления невозможны, так как X<=0\n");
	}
}


/* --- Главная функция --- */
int main() {
	setlocale(LC_ALL, "Rus");

	double x;

	printf("Введите значение <X>:");
	scanf_s("%lf", &x);

	run_all(x);

	return 0;
}