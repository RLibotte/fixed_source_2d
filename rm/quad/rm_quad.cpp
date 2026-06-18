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
#include <tuple>
#include <omp.h>

using namespace std;

#include "../../print/printarray.cpp"
#include "../../print/print_output.cpp"
#include "../../print/print_out.cpp"

#include "../../functions/get_model.cpp"

#include "../../eig/eig.cpp"
#include "../../functions/solve.cpp"

#include "../../leakage/get_quad_l_int.cpp"
#include "../../leakage/get_transverse_leakage.cpp"

#include "./get_matrix.cpp"
#include "./get_b_in.cpp"
#include "./sweep_1.cpp"
#include "./sweep_2.cpp"
#include "./sweep_3.cpp"
#include "./sweep_4.cpp"

#include "../get_psi_in.cpp"

#include "../../functions/get_ref.cpp"
#include "../../functions/get_scalar_flux.cpp"
#include "../../functions/get_psi_p.cpp"
#include "../../functions/get_psi_b.cpp"
#include "../../functions/get_arrays.cpp"
#include "../../functions/get_eig.cpp"
#include "../../functions/getLQn.cpp"
#include "../../functions/getDev.cpp"
#include "../../functions/getS.cpp"
#include "../../functions/getLeakage_psi.cpp"
#include "../../functions/get_abs.cpp"

double rm_quad(string model, const int N, const int M, const double max_dev, const int wx, const int wy){

	auto [mi, n, w, order] = getLQn(N);

	auto [Z, x_size, y_size, ref_o, ref_s, ref_l, ref_n, nodes_x, nodes_y,  sigmat_z, sigmas0_z, sigmas1_z, 
	  q_n, h_x_n, h_y_n, G, zone_config] = get_model(model, wx, wy);

	auto [nxf, nyf, q, h_x, h_y, zcn, z, index, dev_x, MG] = 
		 get_arrays(M, G, x_size, y_size, q_n, nodes_x, nodes_y, h_x_n, h_y_n, zone_config);
		 
	auto [D_x, D_y, V_x, V_y, A_p_inv] =	
		 get_eig(M, G, Z, x_size, y_size, nxf, nyf, zone_config, mi, n, w, sigmat_z, sigmas0_z, sigmas1_z, nodes_x, nodes_y);
		 
	auto [b_in_x, b_in_y, psi_x_p, psi_y_p, l_x_temp, l_y_temp, psi_x_out, psi_y_out,
		  psi_x, psi_y, psi_b_x, psi_b_y, alpha_x, alpha_y, l_x, l_y, scalar_flux_x, scalar_flux_x_old, 
		  scalar_flux_x_out, scalar_flux_y, scalar_flux_y_old, scalar_flux_y_out, psi_x_p_out, psi_y_p_out, 
		  psi_x_old, psi_y_old, psi_in_x_inv_arr, psi_in_y_inv_arr, 
		  c1_x, c2_x, b0_x, b1_x, b2_x, c1_y, c2_y, b0_y, b1_y, b2_y, b_aux_x, b_aux_y, mhx, nhy, A_p_lu, 
		  psi_in_x, psi_in_y, psi_in_x_inv, psi_in_y_inv, psi_x_aux, psi_y_aux] = 
		  get_matrix(M, G, nxf, nyf, x_size, y_size, D_x, D_y, V_x, V_y, h_x, h_y, h_x_n, h_y_n, nodes_x, nodes_y, A_p_inv, zone_config, zcn, mi, n);

	get_psi_in_inv(nxf, nyf, M, G,  D_x, D_y, V_x, V_y, h_x, h_y, psi_in_x_inv, psi_in_y_inv, zone_config, zcn);
	get_psi_in(nxf, nyf, M, G,  D_x, D_y, V_x, V_y, h_x, h_y, psi_in_x, psi_in_y, zone_config, zcn);
	get_psi_aux(nxf, nyf, psi_x_aux, psi_y_aux, psi_in_x, psi_in_y, psi_in_x_inv, psi_in_y_inv);

	clock_t tStart = clock();

	do{ ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		get_transverse_leakage(nxf, nyf, M, G, 3*M/4, M, psi_x, psi_y, mhx, nhy, l_x, l_y);

		sweep_1(M, G, nxf, nyf, l_x, l_y, mi, n, w, psi_x, psi_y,
				q, b_in_x, b_in_y, h_x, h_y, psi_x_out, psi_y_out,
				c1_x, c2_x, c1_y, c2_y, b0_x, b1_x, b2_x, b0_y, b1_y, b2_y, zcn, A_p_inv, mhx, nhy,
				psi_x_aux, psi_y_aux, psi_x_old, psi_y_old);

		if(ref_l == 1) get_ref_l(M, G, nxf, nyf, psi_x);
		if(ref_n == 1) get_ref_n(M, G, nxf, nyf, psi_y);

		get_psi_p(nxf, nyf, G, M, l_x, l_y,	l_x_temp, l_y_temp, q, psi_x_p,	psi_y_p, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, 
				psi_in_x_inv, psi_in_y_inv, psi_x_p_out, psi_y_p_out, psi_x, psi_y);
		get_psi_b(nxf, nyf, M, G, psi_b_x, psi_b_y, D_x, D_y, alpha_x, alpha_y, V_x, V_y, h_x, h_y, psi_x_p_out, psi_y_p_out, zcn);

		get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
		get_scalar_flux(M, G, nxf, nyf, scalar_flux_y, scalar_flux_y_out, psi_b_y, nodes_x, nodes_y, w, x_size, y_size);


		for(int i = 0 ; i < y_size ; i++){
			for(int j = 0 ; j < x_size ; j++){
				for(int g = 0 ; g < G ; ++g){
					scalar_flux_x_out[i][j][g] = (scalar_flux_x_out[i][j][g] + scalar_flux_y_out[i][j][g])/2;
				}
			}
		}

		////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		get_transverse_leakage(nxf, nyf, M, G, 0, M/4, psi_x, psi_y, mhx, nhy, l_x, l_y);

		sweep_2(M, G, nxf, nyf, l_x, l_y, mi, n, w, psi_x, psi_y,
				q, b_in_x, b_in_y, h_x, h_y, psi_x_out, psi_y_out,
				c1_x, c2_x, c1_y, c2_y, b0_x, b1_x, b2_x, b0_y, b1_y, b2_y, zcn, A_p_inv, mhx, nhy, 
				psi_x_aux, psi_y_aux, psi_x_old, psi_y_old);

		if(ref_o == 1) get_ref_o(M, G, nxf, nyf, psi_x);
		if(ref_n == 1) get_ref_n(M, G, nxf, nyf, psi_y);

		get_psi_p(nxf, nyf, G, M, l_x, l_y,	l_x_temp, l_y_temp, q, psi_x_p,	psi_y_p, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, 
				psi_in_x_inv, psi_in_y_inv, psi_x_p_out, psi_y_p_out, psi_x, psi_y);
		get_psi_b(nxf, nyf, M, G, psi_b_x, psi_b_y, D_x, D_y, alpha_x, alpha_y, V_x, V_y, h_x, h_y, psi_x_p_out, psi_y_p_out, zcn);

		get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
		get_scalar_flux(M, G, nxf, nyf, scalar_flux_y, scalar_flux_y_out, psi_b_y, nodes_x, nodes_y, w, x_size, y_size);

		for(int i = 0 ; i < y_size ; i++){
			for(int j = 0 ; j < x_size ; j++){
				for(int g = 0 ; g < G ; ++g){
					scalar_flux_x_out[i][j][g] = (scalar_flux_x_out[i][j][g] + scalar_flux_y_out[i][j][g])/2;
				}
			}
		}

		////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		get_transverse_leakage(nxf, nyf, M, G, M/4, M/2, psi_x, psi_y, mhx, nhy, l_x, l_y);
		
		sweep_3(M, G, nxf, nyf, l_x, l_y, mi, n, w, psi_x, psi_y,
				q, b_in_x, b_in_y, h_x, h_y, psi_x_out, psi_y_out,
				c1_x, c2_x, c1_y, c2_y, b0_x, b1_x, b2_x, b0_y, b1_y, b2_y, zcn, A_p_inv, mhx, nhy, 
				psi_x_aux, psi_y_aux, psi_x_old, psi_y_old);

		if(ref_o == 1) get_ref_o(M, G, nxf, nyf, psi_x);
		if(ref_s == 1) get_ref_s(M, G, nxf, nyf, psi_y);
 
		get_psi_p(nxf, nyf, G, M, l_x, l_y,	l_x_temp, l_y_temp, q, psi_x_p,	psi_y_p, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, 
				psi_in_x_inv, psi_in_y_inv, psi_x_p_out, psi_y_p_out, psi_x, psi_y);
		get_psi_b(nxf, nyf, M, G, psi_b_x, psi_b_y, D_x, D_y, alpha_x, alpha_y, V_x, V_y, h_x, h_y, psi_x_p_out, psi_y_p_out, zcn);

		get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
		get_scalar_flux(M, G, nxf, nyf, scalar_flux_y, scalar_flux_y_out, psi_b_y, nodes_x, nodes_y, w, x_size, y_size);

		for(int i = 0 ; i < y_size ; i++){
			for(int j = 0 ; j < x_size ; j++){
				for(int g = 0 ; g < G ; ++g){
					scalar_flux_x_out[i][j][g] = (scalar_flux_x_out[i][j][g] + scalar_flux_y_out[i][j][g])/2;
				}
			}
		}

		////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		get_transverse_leakage(nxf, nyf, M, G, M/2, 3*M/4, psi_x, psi_y, mhx, nhy, l_x, l_y);
		
		sweep_4(M, G, nxf, nyf, l_x, l_y, mi, n, w, psi_x, psi_y,
				q, b_in_x, b_in_y, h_x, h_y, psi_x_out, psi_y_out,
				c1_x, c2_x, c1_y, c2_y, b0_x, b1_x, b2_x, b0_y, b1_y, b2_y, zcn, A_p_inv, mhx, nhy, 
				psi_x_aux, psi_y_aux, psi_x_old, psi_y_old);

		if(ref_l == 1) get_ref_l(M, G, nxf, nyf, psi_x);
		if(ref_s == 1) get_ref_s(M, G, nxf, nyf, psi_y);

		// ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		get_psi_p(nxf, nyf, G, M, l_x, l_y,	l_x_temp, l_y_temp, q, psi_x_p,	psi_y_p, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, 
				psi_in_x_inv, psi_in_y_inv, psi_x_p_out, psi_y_p_out, psi_x, psi_y);
		get_psi_b(nxf, nyf, M, G, psi_b_x, psi_b_y, D_x, D_y, alpha_x, alpha_y, V_x, V_y, h_x, h_y, psi_x_p_out, psi_y_p_out, zcn);

		get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
		get_scalar_flux(M, G, nxf, nyf, scalar_flux_y, scalar_flux_y_out, psi_b_y, nodes_x, nodes_y, w, x_size, y_size);

		for(int i = 0 ; i < y_size ; i++){
			for(int j = 0 ; j < x_size ; j++){
				for(int g = 0 ; g < G ; ++g){
					scalar_flux_x_out[i][j][g] = (scalar_flux_x_out[i][j][g] + scalar_flux_y_out[i][j][g])/2;
				}
			}
		}

		dev_x = getdev(x_size, y_size, G, scalar_flux_x_out, scalar_flux_x_old); //////////////////////////////////////////		
		scalar_flux_x_old = scalar_flux_x_out;

		/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		// dev_x = getdev(nxf, nyf, MG, psi_x, psi_x_old); 				
		// psi_x_old = psi_x;
		// psi_y_old = psi_y;

		/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		z++;

		// printf("%d --> %.6e \n", z, dev_x);

	} while(dev_x > max_dev);
	// } while(z < 100);


		// get_psi_p(nxf, nyf, G, M, l_x, l_y,	l_x_temp, l_y_temp, q, psi_x_p,	psi_y_p, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, 
		// 		psi_in_x_inv, psi_in_y_inv, psi_x_p_out, psi_y_p_out, psi_x, psi_y);
		// get_psi_b(nxf, nyf, M, G, psi_b_x, psi_b_y, D_x, D_y, alpha_x, alpha_y, V_x, V_y, h_x, h_y, psi_x_p_out, psi_y_p_out, zcn);

		// get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
		// get_scalar_flux(M, G, nxf, nyf, scalar_flux_y, scalar_flux_y_out, psi_b_y, nodes_x, nodes_y, w, x_size, y_size);

		// for(int i = 0 ; i < y_size ; i++){
		// 	for(int j = 0 ; j < x_size ; j++){
		// 		for(int g = 0 ; g < G ; ++g){
		// 			scalar_flux_x_out[i][j][g] = (scalar_flux_x_out[i][j][g] + scalar_flux_y_out[i][j][g])/2;
		// 		}
		// 	}
		// }

	// print_flux(scalar_flux_x, "scalar_flux"); 
	print_flux(scalar_flux_x_out, "scalar_flux_out"); 

	// cout << z << endl;

	double finaltime = (double)(clock() - tStart)/CLOCKS_PER_SEC;

	print_flux(psi_x, "psi_x");
	print_flux(psi_y, "psi_y");

	///////////////////////////////////////////////////////////////////////////////////////////////////////////////

	// double ref1 = 1.676e+00,
	// 	   ref2 = 4.159e-02, 
	// 	   ref3 = 1.992e-03, 
	// 	   ref4 = 2.144e-01, 
	// 	   ref5 = 4.004e-02;

	// double reg1 = (scalar_flux_x_out[3][0][0]*5+scalar_flux_x_out[2][0][0]*20)/25,
	// 	   reg2 = (scalar_flux_x_out[1][0][0]*5+scalar_flux_x_out[0][0][0]*20)/25,
	// 	   reg3 = (scalar_flux_x_out[0][1][0]*4+scalar_flux_x_out[0][2][0]*16+scalar_flux_x_out[1][1][0]*1+scalar_flux_x_out[1][2][0]*4)/25,
	// 	   reg4 = scalar_flux_x_out[3][1][0], 
	// 	   reg5 = scalar_flux_x_out[1][1][0];

	// 	   reg1 = std::trunc(reg1 * 1000.0) / 1000.0;
	// 	   reg2 = std::trunc(reg2 * 100000.0) / 100000.0;
	// 	   reg3 = std::trunc(reg3 * 1000000.0) / 1000000.0;
	// 	   reg4 = std::trunc(reg4 * 10000.0) / 10000.0;
	// 	   reg5 = std::trunc(reg5 * 100000.0) / 100000.0;

	// double dev1 = fabs(ref1 - reg1)/ref1 * 100;
	// double dev2 = fabs(ref2 - reg2)/ref2 * 100;
	// double dev3 = fabs(ref3 - reg3)/ref3 * 100;
	// double dev4 = fabs(ref4 - reg4)/ref4 * 100;
	// double dev5 = fabs(ref5 - reg5)/ref5 * 100;

	// printf("%d x %d -- %.3e (%.3f) -- %.3e (%.3f) -- %.3e (%.3f) -- %.3e (%.3f) -- %.3e (%.3f)\n", wx, wy, reg1, dev1, reg2, dev2, reg3, dev3, reg4, dev4, reg5, dev5);

	/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	// get_psi_p(nxf, nyf, G, M, l_x, l_y,	l_x_temp, l_y_temp, q, psi_x_p,	psi_y_p, A_p_lu, b_in_x, b_in_y, alpha_x, alpha_y, 
	// 	psi_in_x_inv, psi_in_y_inv, psi_x_p_out, psi_y_p_out, psi_x, psi_y);
	
	// get_psi_b(nxf, nyf, M, G, psi_b_x, psi_b_y, D_x, D_y, alpha_x, alpha_y, V_x, V_y, h_x, h_y, psi_x_p_out, psi_y_p_out, zcn);
	
	// get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_b_x, nodes_x, nodes_y, w, x_size, y_size);
	// get_scalar_flux(M, G, nxf, nyf, scalar_flux_y, scalar_flux_y_out, psi_b_y, nodes_x, nodes_y, w, x_size, y_size);

	// for(int i = 0 ; i < y_size ; i++){
	// 	for(int j = 0 ; j < x_size ; j++){
	// 		for(int g = 0 ; g < G ; ++g){
	// 			scalar_flux_x_out[i][j][g] = (scalar_flux_x_out[i][j][g] + scalar_flux_y_out[i][j][g])/2;
	// 		}
	// 	}
	// }
 
	// print_flux(scalar_flux_x_out, "scalar_flux"); 

	// printf("%.8e \n", scalar_flux_x_out[1][2][0]);

	// printf("%.4e \n", scalar_flux_x_out[0][4][0]);

	// print_flux(psi_x, "psi_x");
	// print_flux(psi_y, "psi_y");

	/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // auto [t_abs_x_out, t_abs_x] = 
    // 	get_abs(G, x_size, y_size, nxf, nyf, sigmat_z, sigmas0_z, h_x_n, h_y_n, h_x, h_y, scalar_flux_x, scalar_flux_x_out, zone_config, zcn);

	// print_flux(t_abs_x_out, "t_abs_x_out");

	/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	// auto [J_x, J_y] = getLeak_psi(M, x_size, y_size, nxf, nyf, G, h_x, h_y, psi_x, psi_y, mi, n, w, nodes_x, nodes_y);
	// 	print_leakage_out(M, G, x_size, y_size, J_x, J_y);

	/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	return finaltime;

}

int main(){

	clock_t tStart = clock();

    const int num_threads = 1;
	omp_set_num_threads(num_threads);
    #pragma omp parallel master
    {
    	printf("%d THREADS\n", omp_get_num_threads());
    }

	const int N = 4;
	const int M = N*(N+2)/2;

	double max_dev = pow(10, -5);

	string model = "01";

	const int wx = 3;
	const int wy = wx;

	double time;

	time = rm_quad(model, N, M, max_dev, wx, wy);

	// vector<int> wx_vec = {1,2,3,4,5,6,7,8,9,10};

	// double time;
	// int iter = 1;

	// for(int i = 0 ; i < wx_vec.size() ; i++){
	// 	printf("wx = %d \n\n", wx_vec[i]);
	// 	time = 0;
	// 	for(int j = 0 ; j < iter ; j++){
	// 		time += rm_quad(model, N, M, max_dev, wx_vec[i], wx_vec[i]);
	// 	}
	// 	printf(" %6f \n\n", time/iter);
	// }

	// printf("Time taken: %.6f s\n\n", (double)(clock() - tStart)/CLOCKS_PER_SEC);

	return 0;
}
