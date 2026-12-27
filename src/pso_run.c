#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <string.h>
#include <omp.h>
#include <mkl.h>
#include "main.h"
#include "core_funcs.h"
#include "helper_funcs.h"
#include "pso_run.h"
#include "read_write.h"
#include "universal.h"
#include "pcg_basic.h"


static double* ref_score = NULL;

int sort_elites(const void* a, const void* b) {
	const int idx_a = *(const int*) a;
	const int idx_b = *(const int*) b;

	if (ref_score[idx_a] < ref_score[idx_b]) return -1;
	if (ref_score[idx_a] > ref_score[idx_b]) return 1;
	return 0;
}

int TS_cost_func(
	const int p,
	const int dim, 
	const int atomn,
	const Constants* restrict const_arr,
	const double* restrict trans_vec,
	Swarm* swarm,
	SwarmProperties* swarm_props,
	Scratch* thread_scratch
) {
	int dp = dim * p;
	int dd = dim * dim * p;
	int p3 = 3 * p;
	int p9 = 9 * p;

	// calc energy, gradient, hessian and check for step validity
	int invalid_step = lennard_jones(CALC_HESS, S(x[dp]), atomn, const_arr, S(e[p]), S(g[dp]), P(H[dd]));
	if (invalid_step)
		return 1;

	// calc the squared gradient norm
	*S(g_norm_sq[p]) = sq_norm(dim, S(g[dp]));

	// ---[ project external modes out ]----------------------------
	//
	it_diag(S(x[dp]), atomn, const_arr->weights_vec, P(IT_eigval[p3]), P(IT_eigvec[p9]));

	int intn = int_transformation_gen(
		dim, atomn, const_arr,
		trans_vec, R(rot_vec),
		P(IT_eigvec[p9]),
		S(x[dp]),
		P(H[dd]), R(H_mwc),
		R(v),
		R(D)
	);
	*(P(intn[p])) = intn;
	double* D_int_t = &R(D[dim * (dim - intn)]);

	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, dim, intn, dim, 1, R(H_mwc), dim, D_int_t, dim, 0, R(H_DT_int), intn);
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, intn, intn, dim, 1, D_int_t, dim, R(H_DT_int), intn, 0, R(H_int), intn);
	//
	// -------------------------------------------------------------

	// calc hessian eigvals & eigvecs
	memcpy(P(H_eigvec[dd]), R(H_int), intn * intn * sizeof(double));
	LAPACKE_dsyev(LAPACK_ROW_MAJOR, 'V', 'U', intn, P(H_eigvec[dd]), intn, P(H_eigval[dp]));

	// ---[ PRFO step ]---------------------------------------------
	//
	// calc the prfo step in internal mode dimensions
	PRFO_step(
		dim, intn, 1, const_arr,
		S(g[dp]), P(H_eigval[dp]), P(H_eigvec[dd]),
		D_int_t,
		R(g_mwc), R(f),
		R(k_mode_m), R(i_mode_m),
		R(prfo_step_int)
	);

	// convert the step back to dim dimensions
	cblas_dgemv(CblasRowMajor, CblasTrans, intn, dim, 1, D_int_t, dim, R(prfo_step_int), 1, 0, R(prfo_step), 1);
	//
	// -------------------------------------------------------------

	return 0;
}

int ring_top_lb(int p, int swarm_size, int ringn, int* is_elite, Swarm* swarm) {
	int lb_idx = p;
	double lb_f_p = *S(tm_pb_f[p]);
	for (int n = - ringn; n < ringn + 1; n++) {
		int idx = (n < 0) ? (p + n + swarm_size) % swarm_size : (p + n) % swarm_size;
		if (idx == p) continue;

		if (!is_elite[idx] && *S(tm_pb_f[idx]) < lb_f_p) {
			lb_f_p = *S(tm_pb_f[idx]);
			lb_idx = idx;
		}
	}

	return lb_idx;
}

int dring_top_lb(int p, int swarm_size, int dringn, int* is_elite, Swarm* swarm) {
	int lb_idx = p;
	double lb_f_p = *S(tm_pb_f[p]);
	for (int n = 1; n < dringn + 1; n++) {
		int idx = (n < 0) ? (p + n + swarm_size) % swarm_size : (p + n) % swarm_size;

		if (!is_elite[idx] && *S(tm_pb_f[idx]) < lb_f_p) {
			lb_f_p = *S(tm_pb_f[idx]);
			lb_idx = idx;
		}
	}

	return lb_idx;
}

double score_f(
	const int dim,
	const double e,
	const double* v,
	const double* prfo_step
) {
	const double* p = prfo_step;

	double v_norm = sqrt(sq_norm(dim, v));
	double p_norm = sqrt(sq_norm(dim, p));
	double v_dot_p = dot(dim, v, 1, p, 1);
	double cos_theta = v_dot_p / (v_norm * p_norm);

	return (p_norm * exp(e));
}

void pso_run(PSO_Parameters params) {

	// ---[ PREREQS ]-----------------------------------------------
	Mol* guess_geoms = params.guess_geoms;
	const int swarm_size = params.swarm_size;
	const int eliten = params.eliten;
	const int max_iter = params.max_iter;
	unsigned int seed = params.seed;
	const double x_pert_scalar = params.x_pert_scalar;
	const double v_pert_scalar = params.v_pert_scalar;
	const double g_conv_thresh = params.g_conv_thresh;

	const int atomn = guess_geoms->atomn;
	const int dim = 3 * atomn;
	const size_t particle_size = dim * sizeof(double);
	const int uniq_comb = (atomn * atomn - atomn) / 2;
	const int guessn = guess_geoms->guessn;

	// pre calc constants
	Constants* const_arr = precalc_const(atomn, guess_geoms->types, ATOM_TYPE_BUFFER, params.dimensionless);
	double mean_sigma = 0, mean_epsilon = 0, mean_mass = 0;
	for (int i = 0; i < atomn; i++) {
		mean_mass += const_arr->weights_vec[i];
		for (int j = i + 1; j < atomn; j++) {
			mean_sigma += const_arr->s_m[atomn * i + j];
			mean_epsilon += const_arr->e_m[atomn * i + j];
		}
	}
	mean_sigma /= uniq_comb;
	mean_epsilon /= uniq_comb;
	mean_mass /= atomn;
	// -------------------------------------------------------------

	// ---[ PSO PARAMS ]--------------------------------------------
	const double max_x_perturbation = x_pert_scalar *  mean_sigma;
	const double max_v_perturbation = v_pert_scalar * mean_sigma;

	const double w_start = 0.749, w_end = 0.749;
	const double v_max_start = 1.0 * mean_sigma, v_max_end = 1.000 * mean_sigma;
	const int explor_iter_max = 1000;
	const int explor_iter = (max_iter < explor_iter_max) ? max_iter : explor_iter_max;

	const double similarity_thresh = 1E-6 * mean_mass * mean_sigma * mean_sigma;

	// -------------------------------------------------------------

	// ---[ one off stuff ]-----------------------------------------
	// init elites arrs
	int elites[eliten];
	int is_elite[swarm_size], scoreboard[swarm_size];
	for (int p = 0; p < swarm_size; p++) {
		is_elite[p] = 0;
		scoreboard[p] = p;
	}

	// calc mol mass
	double mol_weight = 0;
	for (int i = 0; i < atomn; i++)
		mol_weight += const_arr->weights_vec[i];

	// initialize and normalize the translational vectors
	double trans_vec[3][dim];
	memset(trans_vec, 0, sizeof(trans_vec));
	double inv_sqrt_M = 1 / sqrt(mol_weight);
	for (int i = 0; i < atomn; i++) {
		double w = const_arr->sqrt_weights_vec[i] * inv_sqrt_M;
		trans_vec[0][3 * i] = w;
		trans_vec[1][3 * i + 1] = w;
		trans_vec[2][3 * i + 2] = w;
	}

	// get the block size of each swarm and swarm_prop memory block
	// in order to use only one memcpy when updating pbs and prev iter arrays
	size_t swarm_mem_size = swarm_size * (3 * dim + 3) * sizeof(double);
	size_t swarm_props_mem_size = swarm_size * ((2 * dim * dim + dim + 12) * sizeof(double) + sizeof(long long int));

	// ---[ RNG init ]----------------------------------------------
	pcg32_random_t swarm_rng_ptrs[swarm_mem_size];

	// initialize the seed generation based on the master seed
	pcg32_srandom(seed, 327ULL);
	for (int p = 0; p < swarm_size; p++) {
		uint64_t seed_p = pcg32_random();
		pcg32_srandom_r(&swarm_rng_ptrs[p], seed_p, 327ULL);
	}
	// -------------------------------------------------------------

	// set the swarms graph topology function
	int (*find_lb)(int, int, int, int*, Swarm*);
	switch (params.graph_top) {
	case DRING:
		find_lb = &dring_top_lb;
		break;
	case RING:
		find_lb = &ring_top_lb;
		break;
	default:
		fprintf(stderr, "Invalid graph topology, exiting.");
		exit(1);
	}
	
	// -------------------------------------------------------------


	// ===[ INIT SWARM ]============================================

	Swarm* swarm = NULL;
	SwarmProperties* swarm_props = NULL;
	// Kabsch_Arrays* kabsch_block = NULL;
	Scratch* scratch = NULL;
	IntScratch* iscratch = NULL;

	swarm_alloc(swarm_size, dim, 4 * swarm_mem_size, 4 * swarm_props_mem_size, &swarm, &swarm_props);
	scratch_alloc(swarm_size, dim, atomn, &scratch, &iscratch);

	// center each guess geom
	double* com = scratch->com;
	for (int g = 0; g < guessn; g++) {
		calc_com(&guess_geoms->coords[dim * g], atomn, const_arr->weights_vec, mol_weight, com);
		shift_to(&guess_geoms->coords[dim * g], com, dim);
	}

	// ---[ parallel init ]-----------------------------------------
	#pragma omp parallel for schedule(guided, 2)
	for (int p = 0; p < swarm_size; p++) {

		int dp = dim * p;
		int dd = dim * dim * p;
		int p3 = 3 * p;
		int p9 = 9 * p;

		// handle which geom the guess starts from and whether to perturb it or not
		int guess_idx_p = p * guessn / swarm_size;
		int dont_perturb;
		if (!params.keep_guess)
			dont_perturb = (p == (guess_idx_p * swarm_size + guessn - 1) / guessn) ? 1 : 0;
		else
			dont_perturb = 1;

		int thread_number = omp_get_thread_num();
		Scratch* thread_scratch = &scratch[thread_number];
		IntScratch* thread_iscratch = &iscratch[thread_number];

		// set the initial positions based on the particles corresponding guess geom
		// and randomize its velocity
		for (int d = 0; d < dim; d++) {
			S(x[dp])[d] = guess_geoms->coords[dim * guess_idx_p + d];
			double r_v = ldexp(pcg32_random_r(&swarm_rng_ptrs[p]), -32);
			S(v[dp])[d] = r_v * 2 * max_v_perturbation - max_v_perturbation;
		}

		// apply or not a random position perturbation
		if (dont_perturb)
			goto center;

	re_init:
		for (int d = 0; d < dim; d++) {
			double r_x = ldexp(pcg32_random_r(&swarm_rng_ptrs[p]), -32);
			S(x[dp])[d] = guess_geoms->coords[dim * guess_idx_p + d] + r_x * 2 * max_x_perturbation - max_x_perturbation;
		}

		// center to com
	center:
		calc_com(S(x[dp]), atomn, const_arr->weights_vec, mol_weight, R(com));
		shift_to(S(x[dp]), R(com), dim);
		shift_to(S(v[dp]), R(com), dim);

		// big calcs for the cost function go here.
		// if the initialization results in an atom colission then the particle is re-initialized
		int invalid_step = TS_cost_func(
			p, dim, atomn,
			const_arr, trans_vec[0],
			swarm, swarm_props,
			thread_scratch
		);
		if (invalid_step)
			goto re_init;

		// score particle
		*S(f[p]) = score_f(dim, *S(e[p]), S(v[dp]), R(prfo_step));
	}
	// update bests
	memcpy((char*) (swarm->pb_v), (char*) (swarm->v), swarm_mem_size);
	memcpy((char*) (swarm_props->pb_H), (char*) (swarm_props->H), swarm_props_mem_size);

	// ---[ serial elites init ]------------------------------------
	ref_score = swarm->pb_f;
	qsort(scoreboard, swarm_size, sizeof(int), sort_elites);

	for (int k = 0; k < eliten; k++) {
		is_elite[scoreboard[k]] = 1;
		elites[k] = scoreboard[k];
	}
	// -------------------------------------------------------------


	// =============================================================


	// =============================================================
	// ===[ PSO OPT RUN ]===========================================
	// =============================================================

	for (int iter = 0; iter < max_iter; iter++) {

		double pso_progress = (iter < explor_iter) ? (double) iter / explor_iter : 1;
		double end_of_run_factor = pso_progress;

		double w = w_start - (w_start - w_end) * end_of_run_factor;
		double v_max = v_max_start - (v_max_start - v_max_end) * end_of_run_factor;

		double phi_max = 24 * (1 - w * w) / (7 - 5 * w);
		double phi = 0.8 * phi_max;

		double a1_start = 0.5, a1_end = 1 - a1_start;
		double a2_start = 0.5, a2_end = 1 - a2_start;
		double a1 = a1_start - (a1_start - a1_end) * end_of_run_factor;
		double a2 = a2_start - (a2_start - a2_end) * end_of_run_factor;

		double c1 = a1 * phi;
		double c2 = a2 * phi;
		// double c1 = 1.49445;
		// double c2 = 1.49445;

		// store prev iter
		memcpy((char*) (swarm->tm_v), (char*) (swarm->v), swarm_mem_size);
		memcpy((char*) (swarm->tm_pb_v), (char*) (swarm->pb_v), swarm_mem_size);
		memcpy((char*) (swarm_props->tm_H), (char*) (swarm_props->H), swarm_props_mem_size);
		memcpy((char*) (swarm_props->tm_pb_H), (char*) (swarm_props->pb_H), swarm_props_mem_size);

		// ---[ parallel run ]------------------------------------------
		#pragma omp parallel for schedule(guided, 2)
		for (int p = 0; p < swarm_size; p++) {

			int dp = dim * p;
			int dd = dim * dim * p;
			int p3 = 3 * p;
			int p9 = 9 * p;

			int thread_number = omp_get_thread_num();
			Scratch* thread_scratch = &scratch[thread_number];
			IntScratch* thread_iscratch = &iscratch[thread_number];

			// find the local best based on the specified graph topology
			int lb_idx = find_lb(p, swarm_size, params.neigh_count, is_elite, swarm);
			double* lb_x_p = S(tm_pb_x[lb_idx * dim]);

			// this cuts off the social term for elites.
			// idk if its needed since for elites the social term is equal to the
			// personal attractor so its just double dipping. the same can be said for
			// other non-elite local bests. results are better with the term cut off tho
			double c2_p = (is_elite[p]) ? 0 : c2;

			// calc velocity update
			for (int d = 0; d < dim; d++) {
				double r1 = ldexp(pcg32_random_r(&swarm_rng_ptrs[p]), -32);
				double r2 = ldexp(pcg32_random_r(&swarm_rng_ptrs[p]), -32);

				S(v[dp])[d] *= w;
				S(v[dp])[d] += c1 * r1 * (S(tm_pb_x[dp])[d] - S(x[dp])[d]);
				S(v[dp])[d] += c2_p * r2 * (lb_x_p[d] - S(x[dp])[d]);

				S(v[dp])[d] = (S(v[dp])[d] > v_max) ? v_max : S(v[dp])[d];
				S(v[dp])[d] = (S(v[dp])[d] < - v_max) ? - v_max : S(v[dp])[d];

				// update positions
				S(x[dp])[d] += S(v[dp])[d];
			}

			// center to com
			calc_com(S(x[dp]), atomn, const_arr->weights_vec, mol_weight, R(com));
			shift_to(S(x[dp]), R(com), dim);
			shift_to(S(v[dp]), R(com), dim);

			// big calcs for the cost function go here.
			// if the step results in an atom colission then half the particles velocity
			// and send it to the oposite direction
			int invalid_step = TS_cost_func(
				p, dim, atomn,
				const_arr, trans_vec[0],
				swarm, swarm_props,
				thread_scratch
			);
			if (invalid_step) {
				restore_particle(dim, p, particle_size, swarm, swarm_props);
				for (int d = 0; d < dim; d++)
					S(v[dp])[d] = - 0.5 * S(tm_v[dp])[d];
				continue;
			}

			*S(f[p]) = score_f(dim, *S(e[p]), S(v[dp]), R(prfo_step));

			if (*S(f[p]) < *S(tm_pb_f[p])) {
				// if p is lb or elite then set its velocity (which is 0) equal to the prfo step
				// to minimize downtime
				if (is_elite[p] || lb_idx == p) {
					for (int d = 0; d < dim; d++) {
						S(v[dp])[d] = R(prfo_step)[d];

						S(v[dp])[d] = (S(v[dp])[d] > v_max) ? v_max : S(v[dp])[d];
						S(v[dp])[d] = (S(v[dp])[d] < - v_max) ? - v_max : S(v[dp])[d];
					}
				}
				update_particle_pb(dim, p, particle_size, swarm, swarm_props);
			}
		}
		// ---[ any serial job that needs to be done ]------------------

		// update elites arr
		for (int p = 0; p < swarm_size; p++)
			is_elite[p] = 0;

		ref_score = swarm->pb_f;
		qsort(scoreboard, swarm_size, sizeof(int), sort_elites);

		for (int k = 0; k < eliten; k++) {
			is_elite[scoreboard[k]] = 1;
			elites[k] = scoreboard[k];
		}
	}

	// =============================================================
	// ===[ PSO OPT RUN END ]=======================================
	// =============================================================

	// filter out unique converged particles for a clean printout
	int unique_p_count = 0;
	int unique_p[swarm_size];
	for (int k = 0; k < swarm_size; k++) {
		int idx_k = scoreboard[k];
		if (*S(pb_g_norm_sq[idx_k]) > g_conv_thresh) continue;
		for (int u = 0; u < unique_p_count; u++) {
			int idx_u = unique_p[u];
			if (it_similarity(P(pb_IT_eigval[3 * idx_k]), P(pb_IT_eigval[3 * idx_u]), similarity_thresh))
				goto not_unique;
		}
		unique_p[unique_p_count] = idx_k;
		unique_p_count++;

		int im_freqn = 0;
		int intn = *P(pb_intn[idx_k]);
		for (int i = 0; i < intn; i++)
			if (*P(pb_H_eigval[dim * idx_k + i]) < 0)
				im_freqn++;
	
	not_unique:
		continue;
	}
	// sort the arr with the unique particles based on energy for an even cleaner printout
	ref_score = swarm->pb_e;
	qsort(unique_p, unique_p_count, sizeof(int), sort_elites);

	// double uniqueness_m[swarm_size * swarm_size];
	// for (int i = 0; i < swarm_size; i++) {
	// 	double* coefs_p1 = &swarm_props->pb_IT_eigval[3 * i];
	// 	for (int j = 0; j < swarm_size; j++) {
	// 		double* coefs_p2 = &swarm_props->pb_IT_eigval[3 * j];
	// 		double eigv_norm_sq = it_eigv_similarity_check(coefs_p1, coefs_p2);
	// 		uniqueness_m[swarm_size * i + j] = eigv_norm_sq;
	// 	}
	// }
	// matrix_print_flat("uniqueness matrix:\n", uniqueness_m, swarm_size, swarm_size);

	printf("\nswarm converged to:\n");
	for (int k = 0; k < swarm_size; k++) {
		int idx_p = scoreboard[k];
		int im_freqn = 0;
		int intn = swarm_props->pb_intn[idx_p];
		for (int i = 0; i < intn; i++)
			if (swarm_props->pb_H_eigval[dim * idx_p + i] < 0)
				im_freqn++;
		printf("rank %3d (p = %3d): E = %12.8f kj/mol, ||∇E||² = %.4E, # of ifreq = %3d, λ₁ = %8.4f, score = %.4E",
			k + 1,
			idx_p + 1,
			swarm->pb_e[idx_p],
			swarm->pb_g_norm_sq[idx_p],
			im_freqn,
			swarm_props->pb_H_eigval[dim * idx_p + 0],
			swarm->pb_f[idx_p]
		);

		if (is_elite[idx_p])
			printf("\t <--- is elite");
		printf("\n");
	}

	// sickass print
	printf(	"\n+===[ RESULTS ]===============================================\n");
	for (int k = 0; k < unique_p_count; k++) {
		int idx_k = unique_p[k];

		// count ifreqs
		int im_freqn = 0;
		int intn = swarm_props->pb_intn[idx_k];
		for (int i = 0; i < intn; i++)
			if (swarm_props->pb_H_eigval[dim * idx_k + i] < 0)
				im_freqn++;

		printf(
		   "| particle %4d: E = %12.8f kj/mol, ||∇E||² = %.4E, # of ifreq = %3d, λ₁ = %8.4f, score = %.4E\n",
			idx_k + 1,
			swarm->pb_e[idx_k],
			swarm->pb_g_norm_sq[idx_k],
			im_freqn,
			swarm_props->pb_H_eigval[dim * idx_k + 0],
			swarm->pb_f[idx_k]
		);
	}
	printf("+-------------------------------------------------------------\n");
	printf("| Total stationary points found: %2d\n", unique_p_count);
	printf(	"+=============================================================\n\n");


	// FILE* wfinal = fopen("outfile.out", "w");
	// for (int k = 0; k < swarm_size; k++) {
	// 	int p = scoreboard[k];
	// 	int im_freqn = 0;
	// 	int intn = swarm_props->pb_internal_dim[p];
	// 	for (int i = 0; i < intn; i++)
	// 		if (swarm_props->pb_H_eigval[dim * p + i] < 0)
	// 			im_freqn++;
	// 	double v_norm_sq_p = sq_norm(dim, &swarm->pb_v[dim * p]);
	//
	// 	fprintf(wfinal,
	// 		"\n---[ RANK %3d \t PARTICLE %3d ]---------------------------------\n"
	// 		">> ENERGY = %12.8f kj/mol, ||∇||² = %.4E, # of ifreq = %3d, λ₁ = %8.4f, score = %4E"
	// 		"\n>> ||VELOCITY||² = %12.8f, IT {λ₁, λ₂, λ₃} = {%8.4f, %8.4f, %8.4f}",
	// 		k + 1,
	// 		p + 1,
	// 		swarm->pb_e[p],
	// 		swarm->pb_g_norm_sq[p],
	// 		im_freqn,
	// 		swarm_props->pb_H_eigval[dim * p + 0],
	// 		swarm->pb_f[p],
	// 		v_norm_sq_p, 
	// 		swarm_props->pb_IT_eigval[3 * p],
	// 		swarm_props->pb_IT_eigval[3 * p + 1],
	// 		swarm_props->pb_IT_eigval[3 * p + 2]
	// 	);
	// 	if (is_elite[p])
	// 		fprintf(wfinal, "\t <--- is elite");
	// 	fprintf(wfinal,
	// 		"\n>> GEOM:\n"
	// 		"%d\n\n",
	// 		atomn
	// 	);
	// 	double* pb_x_p = &swarm->pb_x[p * dim];
	// 	for (int a = 0; a < atomn; a++) {
	// 		fprintf(wfinal, "P%d\t%18.12f\t%18.12f\t%18.12f\n", p + 1, pb_x_p[3 * a], pb_x_p[3 * a + 1], pb_x_p[3 * a + 2]);
	// 	}
	// 	fprintf(wfinal, "\n>> VELOCITY VECTOR:\n");
	// 	double* pb_v_p = &swarm->pb_v[p * dim];
	// 	for (int d = 0; d < dim; d++)
	// 		fprintf(wfinal, "%3d\t%12.8f\n", d + 1, pb_v_p[d]);
	// 	fprintf(wfinal, "\n");
	// }
	// fclose(wfinal);

	// matrix_print_flat("best velocity:", &swarm->pb_v[dim * scoreboard[0]], dim, 1);

	// fprintf(wfinal,
	// 	 "%d\n\n", atomn * swarm_size);
	// for (int p = 0; p < swarm_size; p++) {
	// 	double* pb_x_p = &swarm->pb_x[p * dim];
	// 	for (int a = 0; a < atomn; a++) {
	// 		fprintf(wfinal, "P%d\t%18.12f\t%18.12f\t%18.12f\n", p + 1, pb_x_p[3 * a], pb_x_p[3 * a + 1], pb_x_p[3 * a + 2]);
	// 	}
	// }



	free(swarm);
	free(swarm_props);

	// free(kabsch_block);
	free(const_arr);
	free(scratch);
	free(iscratch);
}
