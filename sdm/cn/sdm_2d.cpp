////////////////////////////////////////////////////////////////
//                                                            //
//         Universidade do Estado do Rio de Janeiro           //
//                    Instituto Politécnico                   //
//                           PPGMC                            //
//                                                            //
//              Simulador Transporte de Nêutrons              //
//                                                            //
//               Autor: Rafael Barbosa Libotte                //
//                                                            //
////////////////////////////////////////////////////////////////

#include <iostream>
#include <vector>
#include <stdio.h>
#include <math.h>
#include <fstream>
#include <cstdlib>
#include <tuple>
#include <chrono>
#include <omp.h>

using namespace std;

#include"./var.cpp"

#include "../../print/printarray.cpp"
#include "../../print/print_output.cpp"
#include "../../print/print_out.cpp"

#include "../../functions/get_model.cpp"

#include "../../eig/eig.cpp"
#include "../../functions/solve.cpp"

#include "../../leakage/get_transverse_leakage.cpp"

#include "./get_matrix.cpp"

#include "./sweep_1.cpp"
#include "./sweep_2.cpp"
#include "./sweep_3.cpp"
#include "./sweep_4.cpp"

#include "../../functions/get_ref.cpp"
#include "../../functions/get_scalar_flux.cpp"
#include "../../functions/get_psi_p.cpp"
#include "../../functions/get_arrays.cpp"
#include "../../functions/get_eig.cpp"
#include "../../functions/getLQn.cpp"
#include "../../functions/getDev.cpp"
#include "../../functions/getS.cpp"
#include "../../functions/getLeakage_psi.cpp"
#include "../../functions/get_abs.cpp"

void med_mod_2d(string model, const int N, const int M, const double max_dev, const int wx, const int wy){


	auto [mi, n, w, order] = getLQn(N);

	auto [Z, x_size, y_size, ref_o, ref_s, ref_l, ref_n, nodes_x, nodes_y,  sigmat_z, sigmas0_z, sigmas1_z, 
		  q_n, h_x_n, h_y_n, G, zone_config] = get_model(model, wx, wy);

	auto [nxf, nyf, q, h_x, h_y, zcn, z, index, dev_x, MG] = 
		 get_arrays(M, G, x_size, y_size, q_n, nodes_x, nodes_y, h_x_n, h_y_n, zone_config);

	auto [D_x, D_y, V_x, V_y, A_p_inv] =	
		 get_eig(M, G, Z, x_size, y_size, nxf, nyf, zone_config, mi, n, w, sigmat_z, sigmas0_z, sigmas1_z, nodes_x, nodes_y);

	auto [b_in_x, b_in_y, psi_x_p, psi_y_p, l_x_temp, l_y_temp, SS_x, SS_y,
		  psi_x, psi_y, psi_b_x, psi_b_y, alpha_x, alpha_y, l_x, l_y, scalar_flux_x, scalar_flux_x_old, 
		  scalar_flux_x_out, scalar_flux_y, scalar_flux_y_out, A_p_lu, psi_in_x_lu, psi_in_y_lu, psi_b_x_aux, psi_b_y_aux] = 
		  get_matrix(M, G, nxf, nyf, x_size, y_size, D_x, D_y, V_x, 
		  V_y, h_x, h_y, h_x_n, h_y_n, nodes_x, nodes_y, A_p_inv, zone_config, zcn);

	// for(int i = 0 ; i < nyf ; i++){
	// 	for(int j = 0 ; j < M/4; j++){
	// 		for(int g = 0 ; g < G ; g++){
	// 			psi_x[i][0][j + M*g] = 1;
	// 			psi_x[i][0][j + 3*M/4 + M*g] = 1;
	// 		}
	// 	}
	// }

	vector<vector<vector<double>>>  mi_aux (nyf, vector<vector<double>> (nxf, vector <double>(MG))),
									n_aux (nyf, vector<vector<double>> (nxf, vector <double>(MG))),
									psi_x_old (nyf, vector<vector<double>> (nxf + 1, vector <double>(MG,0))), 
								    psi_y_old (nyf + 1, vector<vector<double>> (nxf, vector <double>(MG,0))),
								    l_x_old (nyf, vector<vector<double>> (nxf, vector <double>(MG, 0)));


	for(int i = 0 ; i < nyf ; i++){
		for(int j = 0 ; j < nxf ; j++){
			for(int k = 0 ; k < M ; k++){
				mi_aux[i][j][k] = mi[k]/h_x[i][j];
				 n_aux[i][j][k] =  n[k]/h_y[i][j];
			}
		}
	}

	// psi_x_old = psi_x;
	// psi_y_old = psi_y;

	D_x.clear(), D_y.clear(), V_x.clear(), V_y.clear(), A_p_inv.clear();

	do{

		/////////////////////////////////////////////// 1 (SO - NE) /////////////////////////////////////////////////////// 
 
		sweep_1(M, G, nxf, nyf, l_x, l_y, mi, n, w, psi_x, psi_y, l_x_temp, l_y_temp, q, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, psi_x_p, psi_y_p,
		 		psi_b_x, psi_b_y, h_x, h_y,psi_in_x_lu, psi_in_y_lu, psi_b_x_aux, psi_b_y_aux, SS_x, SS_y, sigmat_z, sigmas0_z, sigmas1_z, zcn, mi_aux, n_aux, psi_x_old, psi_y_old);

		if(ref_l == 1) get_ref_l(M, G, nxf, nyf, psi_x);
		if(ref_n == 1) get_ref_n(M, G, nxf, nyf, psi_y);

		psi_x_old = psi_x;
		psi_y_old = psi_y;

		///////////////////////////////////////////// 2 (SE - NO) ///////////////////////////////////////////////////////

		sweep_2(M, G, nxf, nyf, l_x, l_y, mi, n, w, psi_x, psi_y, l_x_temp, l_y_temp, q, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, psi_x_p, psi_y_p,
		 		psi_b_x, psi_b_y, h_x, h_y, psi_in_x_lu, psi_in_y_lu, psi_b_x_aux, psi_b_y_aux, SS_x, SS_y, sigmat_z, sigmas0_z, sigmas1_z, zcn, mi_aux, n_aux, psi_x_old, psi_y_old);

		if(ref_o == 1) get_ref_o(M, G, nxf, nyf, psi_x);
		if(ref_n == 1) get_ref_n(M, G, nxf, nyf, psi_y);

		psi_x_old = psi_x;
		psi_y_old = psi_y;

		/////////////////////////////////////////////// 3 (NE - SO) ///////////////////////////////////////////////////////

		sweep_3(M, G, nxf, nyf, l_x, l_y, mi, n, w, psi_x, psi_y, l_x_temp, l_y_temp, q, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, psi_x_p, psi_y_p,
		 		psi_b_x, psi_b_y, h_x, h_y,psi_in_x_lu, psi_in_y_lu, psi_b_x_aux, psi_b_y_aux, SS_x, SS_y, sigmat_z, sigmas0_z, sigmas1_z, zcn, mi_aux, n_aux, psi_x_old, psi_y_old);

		if(ref_o == 1) get_ref_o(M, G, nxf, nyf, psi_x);
		if(ref_s == 1) get_ref_s(M, G, nxf, nyf, psi_y);

		psi_x_old = psi_x;
		psi_y_old = psi_y;

		/////////////////////////////////////////////// 4 (NO - SE) ///////////////////////////////////////////////////////

		sweep_4(M, G, nxf, nyf, l_x, l_y, mi, n, w, psi_x, psi_y, l_x_temp, l_y_temp, q, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, psi_x_p, psi_y_p,
		 		psi_b_x, psi_b_y, h_x, h_y,psi_in_x_lu, psi_in_y_lu, psi_b_x_aux, psi_b_y_aux, SS_x, SS_y, sigmat_z, sigmas0_z, sigmas1_z, zcn, mi_aux, n_aux, psi_x_old, psi_y_old);

		if(ref_l == 1) get_ref_l(M, G, nxf, nyf, psi_x);
		if(ref_s == 1) get_ref_s(M, G, nxf, nyf, psi_y);

		///////////////////////////////////////////// ----------- /////////////////////////////////////////////////////////

		z++;

		// get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
		get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
		get_scalar_flux(M, G, nxf, nyf, scalar_flux_y, scalar_flux_y_out, psi_b_y, nodes_x, nodes_y, w, x_size, y_size);

		for(int i = 0 ; i < y_size ; i++){
			for(int j = 0 ; j < x_size ; j++){
				for(int g = 0 ; g < G ; ++g){
					scalar_flux_x_out[i][j][g] = (scalar_flux_x_out[i][j][g] + scalar_flux_y_out[i][j][g])/2;
				}
			}
		}

		dev_x = getdev(x_size, y_size, G, scalar_flux_x_out, scalar_flux_x_old);
		scalar_flux_x_old = scalar_flux_x_out;

		psi_x_old = psi_x;
		psi_y_old = psi_y;

		// print_flux(psi_x, "psi_x");
		// print_flux(scalar_flux_x_out, "scalar_flux");

		printf("%d --> %.6e \n", z, dev_x);

	} while(dev_x > max_dev);
	// } while(z < 1000);


	// get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
	get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
	// get_scalar_flux(M, G, nxf, nyf, scalar_flux_y, scalar_flux_y_out, psi_b_y, nodes_x, nodes_y, w, x_size, y_size);

	// for(int i = 0 ; i < y_size ; i++){
	// 	for(int j = 0 ; j < x_size ; j++){
	// 		for(int g = 0 ; g < G ; ++g){
	// 			scalar_flux_x_out[i][j][g] = (scalar_flux_x_out[i][j][g] + scalar_flux_y_out[i][j][g])/2;
	// 		}
	// 	}
	// }
 
	// print_flux(scalar_flux_x_out, "scalar_flux");
	
	//////////////////////////////////////////////////////////////////////////////////////

	// auto [J_x, J_y] = getLeak_psi(M, x_size, y_size, nxf, nyf, G, h_x, h_y, psi_x, psi_y, mi, n, w, nodes_x, nodes_y);
	// print_leakage_out(M, G, x_size, y_size, J_x, J_y);

	////////////////////////////////////////////////////////////////////////////////////////

    auto [t_abs_x_out, t_abs_x] = 
    	get_abs(G, x_size, y_size, nxf, nyf, sigmat_z, sigmas0_z, h_x_n, h_y_n, h_x, h_y, scalar_flux_x, scalar_flux_x_out, zone_config, zcn);

    ////////////////////////////////////////////////////////////////////////////////////////

	// print_flux(scalar_flux_x_out, "scalar_flux_x_out");
	print_flux(t_abs_x_out, "t_abs_x_out");

	// print_output(x_size, y_size, nxf, nyf, G, scalar_flux_x_out, t_abs_x_out, "msd");

    // system("python3 ../print_chart/print_chart.py");
}

int main(){

	double clock_start, clock_end;

    clock_start = omp_get_wtime();

    const int num_threads = 1;
	omp_set_num_threads(num_threads);
    #pragma omp parallel
    {
    	printf("%d THREADS\n", omp_get_num_threads());
    }

	string model = "10";

	med_mod_2d(model, N, M, max_dev, wx, wy);

	clock_end = omp_get_wtime();

    printf("Time taken: %.6f s\n\n", clock_end - clock_start);

	return 0;
}