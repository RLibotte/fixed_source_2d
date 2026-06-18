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
		
	const int N = 4;

	double max_dev = pow(10, -5);

	const int wx = 1;
	const int wy = wx;

//---------------------------------------------------------------------------------------

	const int M = N*(N+2)/2;
	vector<double> mi(M);
	vector<double> n (M);
	vector<double> w (M);	