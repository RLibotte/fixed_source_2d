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

void sweep_2(int M, int G, int nxf, int nyf, vector<double> mi, vector<double> n, vector<double> w,
	vector<vector<vector<double>>> &psi_x_b, vector<vector<vector<double>>> &psi_y_b,
	vector<vector<vector<double>>> &psi_x, vector<vector<vector<double>>> &psi_y, 
	vector<vector<double>> &h_x_nodes, vector<vector<double>> &h_y_nodes,
	vector<vector<vector<double>>> &SS_x, vector<vector<vector<double>>> &SS_y, 
	vector<vector<vector<vector<double>>>> &SS_x_1, vector<vector<vector<vector<double>>>> &SS_y_1, 
	vector<vector<vector<double>>> &q_nodes, vector<vector<double>> &sigmat_z, vector<vector<vector<double>>> &sigmas1_z,
	vector<vector<int>> &zcn, vector<vector<vector<vector<double>>>> &den_aux,
	vector<vector<vector<double>>> &aux_x, vector<vector<vector<double>>> &aux_y, vector<vector<vector<vector<double>>>> &s_aux){

	for(int i = nyf - 1 ; i >= 0 ; i--){
		for(int j = nxf - 1 ; j >= 0 ; j--){
			// #pragma parallel for collapse(2)
			for(int g = 0 ; g < G ; ++g){
		    	for(int k = M/4 ; k < M/2 ; k++){
					psi_x_b[i][j][k + g*M] = (psi_x[i][j+1][k + g*M] * aux_x[i][j][k] + psi_y[i+1][j][k + g*M] * aux_y[i][j][k] + s_aux[i][j][g][k]) / den_aux[i][j][g][k];

					psi_y_b[i][j][k + g*M] = (psi_x[i][j+1][k + g*M] * aux_x[i][j][k] + psi_y[i+1][j][k + g*M] * aux_y[i][j][k] + s_aux[i][j][g][k]) / den_aux[i][j][g][k];

					psi_x[i][j][k + g*M] = 2 * psi_x_b[i][j][k + g*M] - psi_x[i][j+1][k + g*M];
					psi_y[i][j][k + g*M] = 2 * psi_y_b[i][j][k + g*M] - psi_y[i+1][j][k + g*M];
				}
			}
		}
    }
}