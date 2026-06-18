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

void sweep_4(const int &M, const int &G, int &nxf, int &nyf, vector<vector<vector<double>>> &l_x,
	 vector<vector<vector<double>>> &l_y, vector<double> &mi, vector<double> &n, vector<double> &w,
	 vector<vector<vector<double>>> &psi_x, vector<vector<vector<double>>> &psi_y, vector<double> &l_x_temp,
	 vector<double> &l_y_temp, vector<vector<vector<double>>> &q, vector<vector<vector<vector<double>>>> &A_p_lu,
	 vector<double> &b_in_x, vector<double> &b_in_y, vector<vector<vector<double>>> &alpha_x, vector<vector<vector<double>>> &alpha_y,
	 vector<double> &psi_x_p, vector<double> &psi_y_p, vector<vector<vector<double>>> &psi_b_x, vector<vector<vector<double>>> &psi_b_y, 
	 vector<vector<double>> &h_x, vector<vector<double>> &h_y, vector<vector<vector<vector<double>>>> &psi_in_x_lu, 
	 vector<vector<vector<vector<double>>>> &psi_in_y_lu, vector<vector<vector<vector<double>>>> &psi_b_x_aux,
	 vector<vector<vector<vector<double>>>> &psi_b_y_aux, vector<vector<double>> &SS_x, vector<vector<double>> &SS_y, 
	 vector<vector<double>> &sigmat_z, vector<vector<vector<double>>> &sigmas0_z, vector<vector<vector<double>>> &sigmas1_z, vector<vector<int>> &zcn,
	 vector<vector<vector<double>>> &mi_aux, vector<vector<vector<double>>> &n_aux, vector<vector<vector<double>>> &psi_x_old, vector<vector<vector<double>>> &psi_y_old){

	int MG = M*G, index;

	for(int i = 0 ; i < nyf ; i++){
		for(int j = 0 ; j < nxf ; j++){
			for(int g = 0 ; g < G ; ++g){
				for(int k = M/2 ; k < 3*M/4 ; ++k){
					index = k + g*M;

					l_x[i][j][index] = mi_aux[i][j][k] * (psi_x_old[i][j+1][index] - psi_x_old[i][j][index]);
					l_y[i][j][index] =  n_aux[i][j][k] * (psi_y_old[i][j][index] - psi_y_old[i+1][j][index]);
				}
			}

			for(int g = 0 ; g < G ; ++g){
				for(int k = 0 ; k < M ; k++){
					index = k + g*M;

					l_x_temp[index] = q[i][j][g] - l_x[i][j][index];
					l_y_temp[index] = q[i][j][g] - l_y[i][j][index];
				}
			}
			
			psi_x_p = mult(A_p_lu[i][j], l_y_temp);
			psi_y_p = mult(A_p_lu[i][j], l_x_temp);

			for(int g = 0 ; g < G ; g++){
				for(int k = 0 ; k < M/4 ; k++){
					index = k + g*M;

					b_in_x[index] = psi_x[i][j][index] - psi_x_p[index];
					b_in_y[index] = (psi_y[i + 1][j][index] - psi_y_p[index]);

					index += M/4;

					b_in_x[index] = (psi_x[i][j + 1][index] - psi_x_p[index]);
					b_in_y[index] = (psi_y[i + 1][j][index] - psi_y_p[index]);

					index += M/4;

					b_in_x[index] = (psi_x[i][j + 1][index] - psi_x_p[index]);
					b_in_y[index] = (psi_y[i][j][index] - psi_y_p[index]);

					index += M/4;

					b_in_x[index] = (psi_x[i][j][index] - psi_x_p[index]);
					b_in_y[index] = (psi_y[i][j][index] - psi_y_p[index]);
				
				}
			}

			alpha_x[i][j] = mult(psi_in_x_lu[i][j], b_in_x);
			alpha_y[i][j] = mult(psi_in_y_lu[i][j], b_in_y);

			for(int k = 0 ; k < MG ; k++){
				psi_b_x[i][j][k] = 0;
				psi_b_y[i][j][k] = 0;
				for(int l = 0 ; l < MG ; l++){
					psi_b_x[i][j][k] = psi_b_x[i][j][k] - psi_b_x_aux[i][j][k][l] * alpha_x[i][j][l];
					psi_b_y[i][j][k] = psi_b_y[i][j][k] - psi_b_y_aux[i][j][k][l] * alpha_y[i][j][l];
				}
				psi_b_x[i][j][k] = psi_b_x[i][j][k] + psi_x_p[k];
				psi_b_y[i][j][k] = psi_b_y[i][j][k] + psi_y_p[k];
			}

		    for(int g = 0 ; g < G ; ++g){
	    		SS_x[g][0] = 0;
				SS_y[g][0] = 0;

	    		for(int h = 0 ; h < G ; h++){
	        		for(int l = 0 ; l < M ; l++){
		            	SS_x[g][0] = SS_x[g][0] + sigmas0_z[zcn[i][j]][h][g] * w[l] * psi_b_x[i][j][l + h*M];
		            	SS_y[g][0] = SS_y[g][0] + sigmas0_z[zcn[i][j]][h][g] * w[l] * psi_b_y[i][j][l + h*M];
		            }
		        }
	            SS_x[g][0] *= 0.25;
	            SS_y[g][0] *= 0.25;
		    }

		    
		    // #pragma parallel for collapse(2) shared(psi_x, psi_y)
		    for(int g = 0 ; g < G ; ++g){
		    	for(int k = 0 ; k < M/4 ; k++){
		    		SS_x[g][1] = 0;
					SS_y[g][1] = 0;
		    		for(int h = 0 ; h < G ; h++){
			        	for(int l = 0 ; l < M ; l++){
		        			SS_x[g][1] = SS_x[g][1] + sigmas1_z[zcn[i][j]][h][g] * psi_b_x[i][j][l + h*M] * w[l] * (mi[k + 3*M/4] * mi[l] + n[k + 3*M/4] * n[l]);
			            	SS_y[g][1] = SS_y[g][1] + sigmas1_z[zcn[i][j]][h][g] * psi_b_y[i][j][l + h*M] * w[l] * (mi[k + 3*M/4] * mi[l] + n[k + 3*M/4] * n[l]);
			            }
			        }
					index = k + g*M;
			        
		            SS_x[g][1] *= 0.75;
		            SS_y[g][1] *= 0.75;
			        
					psi_x[i][j+1][index + 3*M/4] = (h_x[i][j] / mi[k + 3*M/4]) * (-l_y[i][j][index + 3*M/4] - sigmat_z[zcn[i][j]][g] * psi_b_x[i][j][index + 3*M/4] + 
						SS_x[g][0] + SS_x[g][1] +
						q[i][j][g]) + psi_x[i][j][index + 3*M/4];

					psi_y[i+1][j][index + 3*M/4] = (h_y[i][j] / fabs(n[k + 3*M/4])) * (-l_x[i][j][index + 3*M/4] - sigmat_z[zcn[i][j]][g] * psi_b_y[i][j][index + 3*M/4] + 
						SS_y[g][0] + SS_y[g][1] +
						q[i][j][g]) + psi_y[i][j][index + 3*M/4];
				}
		    }
		}
	}
}