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
#include <sstream>
#include <filesystem>

using namespace std;

#include "../../print/printarray.cpp"
#include "../../print/print_output.cpp"
#include "../../print/print_out.cpp"

#include "../../functions/get_model.cpp"

#include "./get_matrix.cpp"
#include "./get_psi_b.cpp"
#include "./get_s.cpp"

#include "./sweep_1.cpp"
#include "./sweep_2.cpp"
#include "./sweep_3.cpp"
#include "./sweep_4.cpp"

#include "../../functions/get_ref.cpp"
#include "../../functions/get_scalar_flux.cpp"
#include "../../functions/get_arrays.cpp"
#include "../../functions/getLQn.cpp"
#include "../../functions/getDev.cpp"
#include "../../functions/getS.cpp"
#include "../../functions/getLeakage_psi.cpp"
#include "../../functions/get_abs.cpp"

void dd_2d(string model, const int N, const int M, const double max_dev, const int wx, const int wy){

	auto [mi, n, w, order] = getLQn(N);

	auto [Z, x_size, y_size, ref_o, ref_s, ref_l, ref_n, nodes_x, nodes_y,  sigmat_z, sigmas0_z, sigmas1_z, 
	  q_n, h_x_n, h_y_n, G, zone_config] = get_model(model, wx, wy);

	auto [nxf, nyf, q, h_x, h_y, zcn, z, index, dev_x, MG] = 
		 get_arrays(M, G, x_size, y_size, q_n, nodes_x, nodes_y, h_x_n, h_y_n, zone_config);

	auto [psi_x_b, psi_y_b, scalar_flux_x, scalar_flux_x_old, scalar_flux_x_out, SS_x, SS_y, SS_x_1, SS_y_1, psi_x, psi_x_old, psi_y, den_aux, aux_x, aux_y, s_aux] =
		 get_matrix(x_size, y_size, nxf, nyf, M, G);

	for(int i = 0 ; i < nyf ; i++){
		for(int j = 0 ; j < nxf ; j++){
			for(int k = 0 ; k < M ; k++){

				aux_x[i][j][k] = 2 * fabs(mi[k])/h_x[i][j];
				aux_y[i][j][k] =  2 * fabs(n[k])/h_y[i][j];

		    	for(int g = 0 ; g < G ; ++g){
					den_aux[i][j][g][k] = 2 * fabs(mi[k])/h_x[i][j] + 2 * fabs(n[k])/h_y[i][j] + sigmat_z[zcn[i][j]][g];
				}
			}
		}
	}

	///////////////////////////////////////////////////////////////////////////////////////////////////////////////

	// z = 250;
	// load_output_temp_psi_x(N, M, nxf, nyf, G, psi_x, "DD", model, z, wx);
	// load_output_temp_psi_y(N, M, nxf, nyf, G, psi_y, "DD", model, z, wx);

	///////////////////////////////////////////////////////////////////////////////////////////////////////////////

 	do{

	 	get_psi_b(M*G, nxf, nyf, psi_x, psi_y, psi_x_b, psi_y_b);
		get_s(M, G, nxf, nyf, w, mi, n, sigmas0_z, sigmas1_z, psi_x_b, psi_y_b, SS_x, SS_y, SS_x_1, SS_y_1, zcn);

		for(int i = 0 ; i < nyf ; i++){
			for(int j = 0 ; j < nxf ; j++){
				for(int k = 0 ; k < M ; k++){
			    	for(int g = 0 ; g < G ; ++g){
						s_aux[i][j][g][k] = SS_x[i][j][g] + SS_x_1[i][j][g][k] + q[i][j][g];
					}
				}
			}
		}

		sweep_1(M, G, nxf, nyf, mi, n, w, psi_x_b, psi_y_b, psi_x, psi_y, h_x, h_y, SS_x, SS_y, SS_x_1, SS_y_1, q, sigmat_z, sigmas1_z, zcn, den_aux, aux_x, aux_y, s_aux);
		sweep_2(M, G, nxf, nyf, mi, n, w, psi_x_b, psi_y_b, psi_x, psi_y, h_x, h_y, SS_x, SS_y, SS_x_1, SS_y_1, q, sigmat_z, sigmas1_z, zcn, den_aux, aux_x, aux_y, s_aux);
		sweep_3(M, G, nxf, nyf, mi, n, w, psi_x_b, psi_y_b, psi_x, psi_y, h_x, h_y, SS_x, SS_y, SS_x_1, SS_y_1, q, sigmat_z, sigmas1_z, zcn, den_aux, aux_x, aux_y, s_aux);
		sweep_4(M, G, nxf, nyf, mi, n, w, psi_x_b, psi_y_b,	psi_x, psi_y, h_x, h_y, SS_x, SS_y, SS_x_1, SS_y_1, q, sigmat_z, sigmas1_z, zcn, den_aux, aux_x, aux_y, s_aux);
		
		if(ref_l == 1) get_ref_l(M, G, nxf, nyf, psi_x);
		if(ref_n == 1) get_ref_n(M, G, nxf, nyf, psi_y);
		if(ref_o == 1) get_ref_o(M, G, nxf, nyf, psi_x);
		if(ref_s == 1) get_ref_s(M, G, nxf, nyf, psi_y);

		z++;

		dev_x = getdev(nxf, nyf, MG, psi_x, psi_x_old, max_dev);
		psi_x_old = psi_x;

		///////////////////////////////////////////////////////////////////////////////////////////////////////////////

		get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_x_b, nodes_x, nodes_y, w, x_size, y_size);
		// dev_x = getdev(x_size, y_size, G, scalar_flux_x_out, scalar_flux_x_old, max_dev);
		// scalar_flux_x_old = scalar_flux_x_out;

		// printf("\n\n%d --- %.6e \n", wx, scalar_flux_x_out[1][2][0]);

		// print_flux(scalar_flux_x_out, "scalar_flux_x_out");

		///////////////////////////////////////////////////////////////////////////////////////////////////////////////

		// printf("%.6e --- %d --- %.6e \n", scalar_flux_x_out[1][2][0], z, dev_x);

		// if(z % 50 == 0){
 		// 	print_output_temp_psi_x(N, M, nxf, nyf, G, psi_x, "DD" , model, z, wx);
 		// 	print_output_temp_psi_y(N, M, nxf, nyf, G, psi_y, "DD" , model, z, wx);
		// }

 		printf("%d --> %.6e \n", z, dev_x);

 	} while(dev_x > max_dev);
 	// } while(z < 100);

	get_scalar_flux(M, G, nxf, nyf, scalar_flux_x, scalar_flux_x_out, psi_x_b, nodes_x, nodes_y, w, x_size, y_size);

	///////////////////////////////////////////////////////////////////////////////////////////////////////////////

	// print_flux(scalar_flux_x_out, "scalar_flux_x_out");


	///////////////////////////////////////////////////////////////////////////////////////////////////////////////

	// model 20

	double d1 = scalar_flux_x_out[3][2][0];
	double d2 = scalar_flux_x_out[1][2][0];

	printf("%.5e --- %.5e \n", d1, d2);

	///////////////////////////////////////////////////////////////////////////////////////////////////////////////


	///////////////////////////////////////////////////////////////////////////////////////////////////////////////

	// model 21

	// printf("%d x %d -- %.3e -- %.3e -- %.3e -- %.3e -- %.3e\n", wx*5, wy*5, (scalar_flux_x_out[3][0][0]*5+scalar_flux_x_out[2][0][0]*20)/25, (scalar_flux_x_out[1][0][0]*5+scalar_flux_x_out[0][0][0]*20)/25,
	// 	(scalar_flux_x_out[0][1][0]*4+scalar_flux_x_out[0][2][0]*16+scalar_flux_x_out[1][1][0]*1+scalar_flux_x_out[1][2][0]*4)/25, scalar_flux_x_out[3][1][0], scalar_flux_x_out[1][1][0]);

	///////////////////////////////////////////////////////////////////////////////////////////////////////////////

	// printf("%d --- %.6e \n", wx, scalar_flux_x_out[1][2][0]);

 	// print_flux(psi_x, "psi_x");
 	// print_flux(psi_y, "psi_y");

	// print_flux(scalar_flux_x, "scalar_flux_x");
	// print_psi_out(M, G, wy, wx, nxf, nyf, psi_x, psi_y);
	
	////////////////////////////////////////////////////////////////////////////////////////

	// auto [J_x, J_y] = getLeak_psi(M, x_size, y_size, nxf, nyf, G, h_x, h_y, psi_x, psi_y, mi, n, w, nodes_x, nodes_y);
	// print_leakage_out(M, G, x_size, y_size, J_x, J_y);

	// print2d(J_x, "J_x");

	////////////////////////////////////////////////////////////////////////////////////////

    // auto [t_abs_x_out, t_abs_x] = 
    // 	get_abs(G, x_size, y_size, nxf, nyf, sigmat_z, sigmas0_z, h_x_n, h_y_n, h_x, h_y, scalar_flux_x, scalar_flux_x_out, zone_config, zcn);

    ////////////////////////////////////////////////////////////////////////////////////////

	// print_flux(scalar_flux_x_out, "scalar_flux_x_out");
	// print_flux(t_abs_x_out, "t_abs_x_out");
	// print_flux(t_abs_x, "t_abs_x");

	///////////////////////////////////////////////////

	// printf("g = 1 \n\n");

	// printf("[");
	// for(int i = 0 ; i < nyf ; i++){
	// 	printf("[");
	// 	for(int j = 0 ; j < nxf-1 ; j++){
	// 		printf("%.4e, ", t_abs_x[i][j][0]);
	// 	}
	// 	printf("%.4e], \n", t_abs_x[i][nxf-1][0]);
	// }
	// printf("]\n\n");

	// printf("g = 5 \n\n");

	// printf("[");
	// for(int i = 0 ; i < nyf ; i++){
	// 	printf("[");
	// 	for(int j = 0 ; j < nxf-1 ; j++){
	// 		printf("%.4e, ", t_abs_x[i][j][4]);
	// 	}
	// 	printf("%.4e], \n", t_abs_x[i][nxf-1][4]);
	// }
	// printf("]\n\n");



	// printf("g = 10 \n\n");

	// printf("[");
	// for(int i = 0 ; i < nyf ; i++){
	// 	printf("[");
	// 	for(int j = 0 ; j < nxf-1 ; j++){
	// 		printf("%.4e, ", t_abs_x[i][j][9]);
	// 	}
	// 	printf("%.4e], \n", t_abs_x[i][nxf-1][9]);
	// }
	// printf("]\n\n");


	///////////////////////////////////////////////////

	// ofstream myfile;
	// myfile.open ("example.txt");

	// myfile << "g = 1 \n\n";

	// myfile << "[";
	// for(int i = 0 ; i < nyf ; i++){
	// 	myfile << "[";
	// 	for(int j = 0 ; j < nxf-1 ; j++){
	// 		myfile << t_abs_x[i][j][0] << ", ";
	// 	}
	// 	myfile << t_abs_x[i][nxf-1][0] << "],\n";
	// }
	// myfile << "]\n\n";



	// myfile << "g = 5 \n\n";

	// myfile << "[";
	// for(int i = 0 ; i < nyf ; i++){
	// 	myfile << "[";
	// 	for(int j = 0 ; j < nxf-1 ; j++){
	// 		myfile << t_abs_x[i][j][4] << ", ";
	// 	}
	// 	myfile << t_abs_x[i][nxf-1][4] << "],\n";
	// }
	// myfile << "]\n\n";

	// myfile << "g = 10 \n\n";

	// myfile << "[";
	// for(int i = 0 ; i < nyf ; i++){
	// 	myfile << "[";
	// 	for(int j = 0 ; j < nxf-1 ; j++){
	// 		myfile << t_abs_x[i][j][9] << ", ";
	// 	}
	// 	myfile << t_abs_x[i][nxf-1][9] << "],\n";
	// }
	// myfile << "]\n\n";

	// myfile.close();

	///////////////////////////////////////////////////

	// printf("%d x %d & %.6e & %.6e & %.6e \\\\ \n", nxf, nyf, scalar_flux_x_out[0][3][0], scalar_flux_x_out[0][3][4], scalar_flux_x_out[0][3][9]);

	// print_output(N, x_size, y_size, nxf, nyf, 1, 1, G, scalar_flux_x, t_abs_x, scalar_flux_x, t_abs_x_out, "dd", model);

    // system("python3 ../print_chart/print_chart.py");

}

int main(){

	clock_t tStart = clock();

    const int num_threads = 1;
	omp_set_num_threads(num_threads);
    #pragma omp parallel master
    {
    	// printf("%d THREADS\n", omp_get_num_threads());
    }

	const int N = 6;
	const int M = N*(N+2)/2;

	double max_dev = pow(10, -5);

	// const int wx = 20;
	// const int wy = wx;

	string model = "20";

	// dd_2d(model, N, M, max_dev, wx, wy);




	vector<int> wx_vec = {300};

	double time;
	int iter = 1;

	for(int i = 0 ; i < wx_vec.size() ; i++){
		// printf("wx = %d \n\n", wx_vec[i]);
		time = 0;
		for(int j = 0 ; j < iter ; j++){
			dd_2d(model, N, M, max_dev, wx_vec[i], wx_vec[i]);
		}
		// printf(" %6f \n\n", time/iter);
	}

	// for(int i = 0 ; i < wx_vec.size() ; i++){
	// 	time = rm_quad(model, N, M, max_dev, wx_vec[i], wx_vec[i]);
	// }


	// for(int i = 15 ; i < 16 ; i++){
	// 	dd_2d(model, N, M, max_dev, i * 20, i * 20);
	// }

	// printf("Time taken: %.6f s\n\n", (double)(clock() - tStart)/CLOCKS_PER_SEC);

	return 0;
}
