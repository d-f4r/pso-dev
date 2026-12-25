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


static double* ref_score = NULL;

int sort_elites(const void* a, const void* b) {
	const int idx_a = *(const int*) a;
	const int idx_b = *(const int*) b;

	if (ref_score[idx_a] < ref_score[idx_b]) return -1;
	if (ref_score[idx_a] > ref_score[idx_b]) return 1;
	return 0;
}

int cost_function(
	// in
	const int dim,
	const int atomn,
	const Constants* restrict const_arr,
	const double* restrict trans_vec,
	const double* restrict x_p,

	// out
	double* restrict IT_eigval_p,
	double* restrict IT_eigvec_p,
	double* restrict rot_vec_t,
	double* restrict e_p,
	double* restrict g_p,
	double* restrict g_norm_sq_p,
	double* restrict H_p,
	double* restrict H_eigval_p,
	double* restrict H_eigvec_p,
	int* intn,

	// scratch
	double* restrict g_mwc_t,
	double* restrict f_t,
	double* restrict H_mwc_t,
	double* restrict v_t,
	double* restrict D_t,
	double* restrict H_DT_int_t,
	double* restrict H_int_t,
	double* restrict k_mode_m_t,
	double* restrict i_mode_m_t,
	double* restrict prfo_step_int_t,
	double* restrict prfo_step_t

) {
	// calc energy, gradient, hessian and check for step validity
	int invalid_step = lennard_jones(CALC_HESS, x_p, atomn, const_arr, e_p, g_p, H_p);
	if (invalid_step)
		return 1;

	// calc the squared gradient norm
	*g_norm_sq_p = sq_norm(dim, g_p);

	// ---[ project external modes out ]----------------------------
	//
	it_diag(x_p, atomn, const_arr->weights_vec, IT_eigval_p, IT_eigvec_p);

	*intn = int_transformation_gen(
		dim, atomn, const_arr,
		trans_vec, rot_vec_t,
		IT_eigvec_p,
		x_p,
		H_p, H_mwc_t,
		v_t,
		D_t
	);
	double* D_int_t = &D_t[dim * (dim - *intn)];

	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, dim, *intn, dim, 1, H_mwc_t, dim, D_int_t, dim, 0, H_DT_int_t, *intn);
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, *intn, *intn, dim, 1, D_int_t, dim, H_DT_int_t, *intn, 0, H_int_t, *intn);
	//
	// -------------------------------------------------------------

	// calc hessian eigvals & eigvecs
	memcpy(H_eigvec_p, H_int_t, *intn * *intn * sizeof(double));
	LAPACKE_dsyev(LAPACK_ROW_MAJOR, 'V', 'U', *intn, H_eigvec_p, *intn, H_eigval_p);

	// ---[ PRFO step ]---------------------------------------------
	//
	// calc the prfo step in internal mode dimensions
	PRFO_step(
		dim, *intn, 1, const_arr,
		g_p, H_eigval_p, H_eigvec_p,
		D_int_t,
		g_mwc_t, f_t,
		k_mode_m_t, i_mode_m_t,
		prfo_step_int_t
	);

	// convert the step back to dim dimensions
	cblas_dgemv(CblasRowMajor, CblasTrans, *intn, dim, 1, D_int_t, dim, prfo_step_int_t, 1, 0, prfo_step_t, 1);
	//
	// -------------------------------------------------------------


	return 0;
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

void pso_run(Mol* guess_geoms, int swarm_size, int max_iter, int eliten) {

	// ---[ PREREQS ]-----------------------------------------------
	const int atomn = guess_geoms->atomn;
	const int dim = 3 * atomn;
	const size_t particle_size = dim * sizeof(double);
	const int uniq_comb = (atomn * atomn - atomn) / 2;
	const int search_party = swarm_size;
	const int guessn = guess_geoms->guessn;
	const int guess_swap_p = search_party / guessn;

	// pre calc constants
	Constants* const_arr = precalc_const(atomn, guess_geoms->types, ATOM_TYPE_BUFFER);
	double mean_sigma = 0, mean_epsilon = 0;
	for (int i = 0; i < atomn; i++)
		for (int j = i + 1; j < atomn; j++) {
			mean_sigma += const_arr->s_m[atomn * i + j];
			mean_epsilon += const_arr->e_m[atomn * i + j];
		}
	mean_sigma /= uniq_comb;
	mean_epsilon /= uniq_comb;
	// -------------------------------------------------------------

	// ---[ PSO PARAMS ]--------------------------------------------
	// const double max_x_perturbation = 0.75 *  mean_sigma;
	// const double max_v_perturbation = 0.03 * mean_sigma;
	const double max_x_perturbation = 0.75 *  mean_sigma;
	const double max_v_perturbation = 0.03 * mean_sigma;

	// const double w_start = 0.9, w_end = 0.4;
	const double w_start = 0.749, w_end = 0.749;
	// const double v_max_start = 0.6 * mean_sigma, v_max_end = 0.05 * mean_sigma;
	const double v_max_start = 0.6 * mean_sigma, v_max_end = 0.200 * mean_sigma;
	const int explor_iter_max = 1000;
	const int explor_iter = (max_iter < explor_iter_max) ? max_iter : explor_iter_max;

	const double similarity_thresh_start = 0.04;
	// const double similarity_thresh_start = 1E-7;
	const double similarity_thresh_end = 0.0001;
	// const double similarity_thresh_end = 1E-7;

	const int shuffle_interval = 4000000;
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
	// -------------------------------------------------------------


	// ===[ INIT SWARM ]============================================

	Swarm* swarm = NULL;
	SwarmProperties* swarm_props = NULL;
	// Kabsch_Arrays* kabsch_block = NULL;
	Scratch* scratch = NULL;
	IntScratch* iscratch = NULL;

	swarm_alloc(search_party, dim, 4 * swarm_mem_size, 4 * swarm_props_mem_size, &swarm, &swarm_props);
	scratch_alloc(search_party, dim, atomn, &scratch, &iscratch);

	// // create a seed for each particle bc rand is not thread safe
	// unsigned int swarm_seeds[search_party];
	// for (int p = 0; p < search_party; p++)
	// 	swarm_seeds[p] = (unsigned int) rand() + p * 11;
	unsigned int seed = 1234;

	// center each guess geom
	double* com = scratch->particle_com;
	for (int g = 0; g < guessn; g++) {
		calc_com(&guess_geoms->coords[dim * g], atomn, const_arr->weights_vec, mol_weight, com);
		shift_to(&guess_geoms->coords[dim * g], com, dim);
	}

	// ---[ parallel init ]-----------------------------------------
	#pragma omp parallel for schedule(guided, 2)
	for (int p = 0; p < search_party; p++) {

		int guess_p = p / guess_swap_p;
		guess_p = (guess_p >= guessn) ? guessn - 1 : guess_p;

		int thread_number = omp_get_thread_num();
		Scratch* thread_scratch = &scratch[thread_number];
		IntScratch* thread_iscratch = &iscratch[thread_number];

		// init all swarm variables
		#include "./var_init.inc"

		re_init:
		for (int d = 0; d < dim; d++) {
			x_p[d] = guess_geoms->coords[dim * guess_p + d] + ((double) rand_r(&seed) / RAND_MAX) * 2 * max_x_perturbation - max_x_perturbation;
			v_p[d] = ((double) rand_r(&seed) / RAND_MAX) * 2 * max_v_perturbation - max_v_perturbation;
		}

		// center to com
		calc_com(x_p, atomn, const_arr->weights_vec, mol_weight, com_t);
		shift_to(x_p, com_t, dim);
		shift_to(v_p, com_t, dim);

		// big calcs for the cost function go here.
		// if the initialization results in an atom colission then the particle is re-initialized
		int invalid_step = cost_function(
			dim, atomn, const_arr,
			trans_vec[0], x_p,
			IT_eigval_p, IT_eigvec_p,
			rot_vec_t,
			e_p, g_p, g_norm_sq_p,
			H_p, H_eigval_p, H_eigvec_p,
			(int*) internal_dim_p,
			g_mwc_t, f_t, H_mwc_t,
			v_t, D_t,
			H_DT_int_t,
			H_int_t,
			k_mode_m_t, i_mode_m_t,
			prfo_step_int_t, prfo_step_t
		);
		if (invalid_step)
			goto re_init;

		// score particle
		*f_p = score_f(dim, *e_p, v_p, prfo_step_t);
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

	// ---[ keep only the best from the search party ]--------------
	// Swarm* tmp_swarm = NULL;
	// SwarmProperties* tmp_swarm_props = NULL;
	// Kabsch_Arrays* tmp_kabsch_block = NULL;
	// Scratch* tmp_scratch = NULL;
	// IntScratch* tmp_iscratch = NULL;
	//
	// swarm_alloc(swarm_size, dim, &tmp_swarm, &tmp_swarm_props, &tmp_kabsch_block);
	// scratch_alloc(swarm_size, dim, atomn, &tmp_scratch, &tmp_iscratch);
	//
	// for (int k = 0; k < swarm_size; k++) {
	// 	int idx = scoreboard[k];
	// 	memcpy(&tmp_swarm->x[dim * k], &swarm->x[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm->v[dim * k], &swarm->v[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm->g[dim * k], &swarm->g[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm->pb_x[dim * k], &swarm->pb_x[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm->pb_g[dim * k], &swarm->pb_g[dim * idx], particle_size);
	// 	tmp_swarm->pb_e[k] = swarm->pb_e[idx];
	// 	tmp_swarm->pb_f[k] = swarm->pb_f[idx];
	// 	tmp_swarm->pb_g_norm_sq[k] = swarm->pb_g_norm_sq[idx];
	//
	// 	memcpy(&tmp_swarm->tminus_x[dim * k], &swarm->tminus_x[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm->tminus_v[dim * k], &swarm->tminus_v[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm->tminus_g[dim * k], &swarm->tminus_g[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm->tminus_pb_x[dim * k], &swarm->tminus_pb_x[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm->tminus_pb_g[dim * k], &swarm->tminus_pb_g[dim * idx], particle_size);
	// 	tmp_swarm->tminus_pb_e[k] = swarm->tminus_pb_e[idx];
	// 	tmp_swarm->tminus_pb_f[k] = swarm->tminus_pb_f[idx];
	// 	tmp_swarm->tminus_pb_g_norm_sq[k] = swarm->tminus_pb_g_norm_sq[idx];
	//
	// 	memcpy(&tmp_swarm_props->H[dim * dim * k], &swarm_props->H[dim * dim * idx], dim * particle_size);
	// 	memcpy(&tmp_swarm_props->H_eigval[dim * k], &swarm_props->H_eigval[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm_props->H_eigvec[dim * dim * k], &swarm_props->H_eigvec[dim * dim * idx], dim * particle_size);
	// 	memcpy(&tmp_swarm_props->IT_eigval[3 * k], &swarm_props->IT_eigval[3 * idx], 3 * sizeof(double));
	// 	memcpy(&tmp_swarm_props->IT_eigvec[9 * k], &swarm_props->IT_eigvec[9 * idx], 9 * sizeof(double));
	// 	memcpy(&tmp_swarm_props->pb_H[dim * dim * k], &swarm_props->pb_H[dim * dim * idx], dim * particle_size);
	// 	memcpy(&tmp_swarm_props->pb_H_eigval[dim * k], &swarm_props->pb_H_eigval[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm_props->pb_H_eigvec[dim * dim * k], &swarm_props->pb_H_eigvec[dim * dim * idx], dim * particle_size);
	// 	memcpy(&tmp_swarm_props->pb_IT_eigval[3 * k], &swarm_props->pb_IT_eigval[3 * idx], 3 * sizeof(double));
	// 	memcpy(&tmp_swarm_props->tminus_pb_H[dim * dim * k], &swarm_props->tminus_pb_H[dim * dim * idx], dim * particle_size);
	// 	memcpy(&tmp_swarm_props->tminus_pb_H_eigval[dim * k], &swarm_props->tminus_pb_H_eigval[dim * idx], particle_size);
	// 	memcpy(&tmp_swarm_props->tminus_pb_H_eigvec[dim * dim * k], &swarm_props->tminus_pb_H_eigvec[dim * dim * idx], dim * particle_size);
	// 	memcpy(&tmp_swarm_props->tminus_pb_IT_eigval[3 * k], &swarm_props->tminus_pb_IT_eigval[3 * idx], 3 * sizeof(double));
	//
	// 	tmp_swarm_props->internal_dim[k] = swarm_props->internal_dim[idx];
	// 	tmp_swarm_props->pb_internal_dim[k] = swarm_props->pb_internal_dim[idx];
	// }
	// Swarm* temp_s = swarm;							swarm = tmp_swarm;					tmp_swarm = temp_s;
	// free(tmp_swarm);
	// SwarmProperties* temp_sp = swarm_props;			swarm_props = tmp_swarm_props;		tmp_swarm_props = temp_sp;
	// free(tmp_swarm_props);
	// Kabsch_Arrays* temp_k = kabsch_block;			kabsch_block = tmp_kabsch_block;	tmp_kabsch_block = temp_k;
	// free(tmp_kabsch_block);
	// Scratch* temp_sc = scratch;						scratch = tmp_scratch;				tmp_scratch = temp_sc;
	// free(tmp_scratch);
	// IntScratch* temp_isc = iscratch;				iscratch = tmp_iscratch;			tmp_iscratch = temp_isc;
	// free(tmp_iscratch);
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

		double similarity_thresh = similarity_thresh_start - (similarity_thresh_start - similarity_thresh_end) * end_of_run_factor;

		// store prev iter
		memcpy((char*) (swarm->tminus_v), (char*) (swarm->v), swarm_mem_size);
		memcpy((char*) (swarm->tminus_pb_v), (char*) (swarm->pb_v), swarm_mem_size);
		memcpy((char*) (swarm_props->tminus_H), (char*) (swarm_props->H), swarm_props_mem_size);
		memcpy((char*) (swarm_props->tminus_pb_H), (char*) (swarm_props->pb_H), swarm_props_mem_size);

		// ---[ parallel run ]------------------------------------------
		#pragma omp parallel for schedule(guided, 2)
		for (int p = 0; p < swarm_size; p++) {

			int thread_number = omp_get_thread_num();
			Scratch* thread_scratch = &scratch[thread_number];
			IntScratch* thread_iscratch = &iscratch[thread_number];

			#include "./var_init.inc"

			// ---[ ring-n topology ]-------------------------------------------
			int ringn = 1;
			int lb_idx = p;
			double lb_f_p = swarm->tminus_pb_f[p];
			for (int n = - ringn; n < ringn + 1; n++) {
				int idx = (n < 0) ? (p + n + swarm_size) % swarm_size : (p + n) % swarm_size;
				if (idx == p) continue;

				if (!is_elite[idx] && swarm->tminus_pb_f[idx] < lb_f_p) {
					lb_f_p = swarm->tminus_pb_f[idx];
					lb_idx = idx;
				}
			}
			double* lb_x_p = &swarm->tminus_pb_x[lb_idx * dim];
			double c2_p = (is_elite[p]) ? 0 : c2;
			// -------------------------------------------------------------

			// // ---[ find closest elite ]------------------------------------
			// if ((iter + 1) % shuffle_interval == 0) {
			// 	for (int i = 0; i < eliten; i++) {
			// 		double p_e_similarity = it_eigv_similarity_check(tminus_pb_IT_eigval_p, &swarm_props->tminus_pb_IT_eigval[3 * elites[i]]);
			// 		if (p_e_similarity < similarity_thresh) {
			// 			for (int d = 0; d < dim; d++) {
			// 				x_p[d] += ((double) rand_r(&swarm_seeds[p]) / RAND_MAX) * 2 * max_x_perturbation - max_x_perturbation;
			// 				v_p[d] = ((double) rand_r(&swarm_seeds[p]) / RAND_MAX) * 2 * max_v_perturbation - max_v_perturbation;
			// 				v_p[d] = (v_p[d] > v_max) ? v_max : v_p[d];
			// 				v_p[d] = (v_p[d] < - v_max) ? - v_max : v_p[d];
			// 			}
			// 			goto center;
			// 		}
			// 	}
			// }
			// // -------------------------------------------------------------

			// calc velocity update
			// unsigned int* seed = &swarm_seeds[p];
			for (int d = 0; d < dim; d++) {
				double r1 = (double) rand_r(&seed) / RAND_MAX;
				double r2 = (double) rand_r(&seed) / RAND_MAX;

				v_p[d] *= w;
				v_p[d] += c1 * r1 * (tminus_pb_x_p[d] - x_p[d]);
				v_p[d] += c2_p * r2 * (lb_x_p[d] - x_p[d]);

				v_p[d] = (v_p[d] > v_max) ? v_max : v_p[d];
				v_p[d] = (v_p[d] < - v_max) ? - v_max : v_p[d];

				// update positions
				x_p[d] += v_p[d];
			}

			// center to com
			// center:
			calc_com(x_p, atomn, const_arr->weights_vec, mol_weight, com_t);
			shift_to(x_p, com_t, dim);
			shift_to(v_p, com_t, dim);

			// big calcs for the cost function go here.
			// if the step results in an atom colission then half the particles velocity
			// and send it to the oposite direction
			int invalid_step = cost_function(
				dim, atomn, const_arr,
				trans_vec[0], x_p,
				IT_eigval_p, IT_eigvec_p,
				rot_vec_t,
				e_p, g_p, g_norm_sq_p,
				H_p, H_eigval_p, H_eigvec_p,
				(int*) internal_dim_p,
				g_mwc_t, f_t, H_mwc_t,
				v_t, D_t,
				H_DT_int_t,
				H_int_t,
				k_mode_m_t, i_mode_m_t,
				prfo_step_int_t, prfo_step_t
			);
			if (invalid_step) {
				restore_particle(dim, p, particle_size, swarm, swarm_props);
				for (int d = 0; d < dim; d++)
					v_p[d] = - 0.5 * tminus_v_p[d];
				continue;
			}

			*f_p = score_f(dim, *e_p, v_p, prfo_step_t);
			double prev_score = *tminus_pb_f_p;

			if (*f_p < prev_score) {
				if (is_elite[p] || lb_idx == p) {
					for (int d = 0; d < dim; d++) {
						v_p[d] = prfo_step_t[d];

						v_p[d] = (v_p[d] > v_max) ? v_max : v_p[d];
						v_p[d] = (v_p[d] < - v_max) ? - v_max : v_p[d];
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

		// for (int k = 0; k < eliten; k++) {
		// 	is_elite[scoreboard[k]] = 1;
		// 	elites[k] = scoreboard[k];
		// }

		// set the condition for the elites to be a different structure than the already existing ones
		elites[0] = scoreboard[0];
		is_elite[scoreboard[0]] = 1;
		int elite_count = 1, p = 1;
		while (elite_count < eliten && p < swarm_size) {
			int unique_elite = 1;
			for (int k = 0; k < elite_count; k++)
				if (it_eigv_similarity_check(&swarm_props->pb_IT_eigval[3 * scoreboard[p]], &swarm_props->pb_IT_eigval[3 * elites[k]]) < similarity_thresh) {
					unique_elite = 0;
					break;
				}
			if (unique_elite) {
				elites[elite_count] = scoreboard[p]; 
				is_elite[scoreboard[p]] = 1;
				elite_count++;
			}
			p++;
		}
	}

	// =============================================================
	// ===[ PSO OPT RUN END ]=======================================
	// =============================================================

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
		int intn = swarm_props->pb_internal_dim[idx_p];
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

	FILE* wfinal = fopen("outfile.out", "w");
	for (int k = 0; k < swarm_size; k++) {
		int p = scoreboard[k];
		int im_freqn = 0;
		int intn = swarm_props->pb_internal_dim[p];
		for (int i = 0; i < intn; i++)
			if (swarm_props->pb_H_eigval[dim * p + i] < 0)
				im_freqn++;
		double v_norm_sq_p = sq_norm(dim, &swarm->pb_v[dim * p]);

		fprintf(wfinal,
			"\n---[ RANK %3d \t PARTICLE %3d ]---------------------------------\n"
			">> ENERGY = %12.8f kj/mol, ||∇||² = %.4E, # of ifreq = %3d, λ₁ = %8.4f, score = %4E"
			"\n>> ||VELOCITY||² = %12.8f, IT {λ₁, λ₂, λ₃} = {%8.4f, %8.4f, %8.4f}",
			k + 1,
			p + 1,
			swarm->pb_e[p],
			swarm->pb_g_norm_sq[p],
			im_freqn,
			swarm_props->pb_H_eigval[dim * p + 0],
			swarm->pb_f[p],
			v_norm_sq_p, 
			swarm_props->pb_IT_eigval[3 * p],
			swarm_props->pb_IT_eigval[3 * p + 1],
			swarm_props->pb_IT_eigval[3 * p + 2]
		);
		if (is_elite[p])
			fprintf(wfinal, "\t <--- is elite");
		fprintf(wfinal,
			"\n>> GEOM:\n"
			"%d\n\n",
			atomn
		);
		double* pb_x_p = &swarm->pb_x[p * dim];
		for (int a = 0; a < atomn; a++) {
			fprintf(wfinal, "P%d\t%18.12f\t%18.12f\t%18.12f\n", p + 1, pb_x_p[3 * a], pb_x_p[3 * a + 1], pb_x_p[3 * a + 2]);
		}
		fprintf(wfinal, "\n>> VELOCITY VECTOR:\n");
		double* pb_v_p = &swarm->pb_v[p * dim];
		for (int d = 0; d < dim; d++)
			fprintf(wfinal, "%3d\t%12.8f\n", d + 1, pb_v_p[d]);
		fprintf(wfinal, "\n");
	}
	fclose(wfinal);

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
