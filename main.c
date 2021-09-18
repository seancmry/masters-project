#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_math.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#include <getopt.h>
#include <ctype.h>
extern int optind;

#include "utils.h"
#include "pso.h"
#include "path.h"
#include "defs.h"

static int is_benchmark_name(const char *name);

//==============================================================
//                  BENCHMARK FUNCTIONS
//==============================================================

double pso_ackley(double *vec, int dim, void *params) {
	double c = 2 * M_PI;
	double b = 0.2;
	double a = 20;
	double sum1 = 0;
	double sum2 = 0;
	int i;
	for (i = 0; i < dim; i++) {
		sum1 = sum1 + gsl_pow_2(vec[i]);
		sum2 = sum2 + cos(c * vec[i]);
	}
	double term1 = -a * exp(-b * sqrt(sum1 / dim));
	double term2 = -exp(sum2 / dim);

	return term1 + term2 + a + M_E;
}

double pso_sphere(double *vec, int dim, void *params) {
	double sum = 0;
	int i;
	for (i = 0; i < dim; i++)
		sum += (vec[i] * vec[i]);

	return sum;
}

double pso_rosenbrock(double *vec, int dim, void *params) {
	double sum = 0;
	int i;
	for (i = 0; i < dim - 1; i++)
		sum += 100 * pow((vec[i + 1] - pow(vec[i], 2)), 2) +
		       pow((1 - vec[i]), 2);

	return sum;
}

double pso_griewank(double *vec, int dim, void *params) {
	double sum = 0.;
	double prod = 1.;
	int i;
	for (i = 0; i < dim; i++) {
		sum += pow(vec[i], 2);
		prod *= cos(vec[i] / sqrt(i + 1));
	}

	return sum / 4000 - prod + 1;
}

static int is_benchmark_name(const char *name) {
	return strcmp(name, "ackley") == 0 ||
	       strcmp(name, "rosenbrock") == 0 ||
	       strcmp(name, "griewank") == 0 ||
	       strcmp(name, "sphere") == 0;
}

int main(int argc, char **argv) {
	struct timing_report *stats = malloc(sizeof(struct timing_report));
	if (stats == NULL) {
		fprintf(stderr, "out of memory\n");
		return 1;
	}

	/* Benchmark demos: ./prog sphere|ackley|griewank|rosenbrock */
	if (argc >= 2 && is_benchmark_name(argv[1])) {
		pso_settings_t *settings = NULL;
		start_timer(&(stats->demo_time));
		pso_demo(settings, argc, argv);
		end_timer(&(stats->demo_time));
		print_elapsed_time((char *)"DEMO ", stats->demo_time.start, stats->demo_time.finish);
		free(stats);
		return 0;
	}

	/* Path planning (default). Prefer an explicit map. */
	start_timer(&(stats->serial_time));
	pso_serial(argc, argv);
	end_timer(&(stats->serial_time));
	print_elapsed_time((char *)"SERIAL ", stats->serial_time.start, stats->serial_time.finish);
	free(stats);
	return 0;
}

void pso_demo(pso_settings_t *settings, int argc, char **argv) {
	pso_obj_fun_t obj_fun = NULL;
	(void)argc;

	if (strcmp(argv[1], "ackley") == 0) {
		obj_fun = pso_ackley;
		settings = pso_settings_new(30, -32.8, 32.8);
		printf("Optimising function: ackley (dim=%d, swarm size=%d)\n",
		       settings->dim, settings->size);
	} else if (strcmp(argv[1], "rosenbrock") == 0) {
		obj_fun = pso_rosenbrock;
		settings = pso_settings_new(30, -2.048, 2.048);
		printf("Optimizing function: rosenbrock (dim=%d, swarm size=%d)\n",
		       settings->dim, settings->size);
	} else if (strcmp(argv[1], "griewank") == 0) {
		obj_fun = pso_griewank;
		settings = pso_settings_new(30, -600, 600);
		printf("Optimizing function: griewank (dim=%d, swarm size=%d)\n",
		       settings->dim, settings->size);
	} else if (strcmp(argv[1], "sphere") == 0) {
		obj_fun = pso_sphere;
		settings = pso_settings_new(30, -100, 100);
		printf("Optimizing function: sphere (dim=%d, swarm size=%d)\n",
		       settings->dim, settings->size);
	} else {
		fprintf(stderr, "Unsupported objective function: %s\n", argv[1]);
		return;
	}

	settings->goal = 1e-5;
	settings->size = 20;
	settings->nhood_strategy = PSO_NHOOD_RING;
	settings->nhood_size = 10;
	settings->w_strategy = PSO_W_LIN_DEC;
	settings->steps = 400;
	settings->print_every = 50;

	pso_result_t solution;
	solution.gbest = (double *)malloc(settings->dim * sizeof(double));
	if (solution.gbest == NULL) {
		fprintf(stderr, "out of memory\n");
		pso_settings_free(settings);
		return;
	}

	pso_solve(obj_fun, NULL, &solution, settings);
	printf("Best error: %g\n", solution.error);

	free(solution.gbest);
	pso_settings_free(settings);
}

void pso_serial(int argc, char **argv) {
	optind = 1; /* allow a second getopt pass if main already peeked argv */
	parse_arguments(argc, argv);

	if (inFileHandlePtr == NULL)
		inFileHandlePtr = "sample_map_OpenRooms.txt";

	pso_w_strategy = getPSOParam_w_strategy(pso_w_strategy_select);
	pso_nhood_topology = getPSOParam_nhood_topology(pso_nhood_topology_select);

	printf("Dimension = (%f,%f), Start = (%f,%f), Target = (%f,%f)\n",
	       inHorizonX, inHorizonY, inStartX, inStartY, inEndX, inEndY);
	printf("Map File = %s\n", inFileHandlePtr);
	printf("PSO: c1 = %f, c2 = %f, weight strategy = %d, neighborhood topology = %d\n",
	       pso_c1, pso_c2, pso_w_strategy, pso_nhood_topology);
	if (pso_w_strategy == PSO_W_LIN_DEC)
		printf("\tweight min = %f, weight max = %f\n", pso_w_min, pso_w_max);
	if (pso_nhood_topology_select == PSO_NHOOD_RANDOM)
		printf("\tneighborhood size = %d\n", pso_nhood_size);

	int **map = readMap(inFileHandlePtr, (int)inHorizonY, (int)inHorizonX);
	if (map == NULL) {
		fprintf(stderr, "Failed to read map '%s'\n", inFileHandlePtr);
		return;
	}

	uav_t *uav = initUav(inUavID, inStartX, inStartY, inEndX, inEndY, inStepSize, inVelocity);
	printUav(uav);

	pso_params_t *pso_params = malloc(sizeof(pso_params_t));
	if (pso_params == NULL) {
		fprintf(stderr, "out of memory\n");
		return;
	}
	pso_params->env = initEnv(inOriginX, inOriginY, inHorizonX, inHorizonY, map);
	pso_params->start[0] = uav->position_coords[0];
	pso_params->start[1] = uav->position_coords[1];
	pso_params->stop[0] = uav->target_coords[0];
	pso_params->stop[1] = uav->target_coords[1];
	pso_params->c1 = pso_c1;
	pso_params->c2 = pso_c2;
	pso_params->w_strategy = pso_w_strategy;
	pso_params->w_min = pso_w_min;
	pso_params->w_max = pso_w_max;
	pso_params->nhood_topology = pso_nhood_topology;
	pso_params->nhood_size = pso_nhood_size;
	printEnv(pso_params->env);

	pso_settings_t settings;
	pso_serial_settings(&settings);
	pso_obj_fun_t obj_fun = pso_path;
	pso_set_path_settings(&settings, pso_params, pso_params->env, uav, waypoints);

	/* pso_set_path_settings already sets dim = waypoints * 2 (x,y pairs).
	   Do not overwrite with waypoints * 100 — that blew up the search space. */
	printf("\tNumber of waypoints = %d (dim=%d)\n", waypoints, settings.dim);

	/* Laptop-friendly default; cluster report runs used 10001. */
	settings.steps = 501;
	settings.print_every = 50;

	pso_result_t solution;
	solution.gbest = malloc(settings.dim * sizeof(double));
	if (solution.gbest == NULL) {
		fprintf(stderr, "out of memory\n");
		return;
	}

	pso_solve(obj_fun, pso_params, &solution, &settings);

	int i, count = 0;
	printf("Solution waypoints:\n");
	for (i = 0; i < settings.dim / 2; i++) {
		printf("(%f, %f)\n", solution.gbest[count], solution.gbest[count + 1]);
		count = count + 2;
	}
	printf("Solution distance: %f\n", solution.error);

	int obstacles = pso_path_countObstructions(solution.gbest, settings.dim, pso_params);
	printf("obstacles: %d\n", obstacles);

	free(solution.gbest);
}
