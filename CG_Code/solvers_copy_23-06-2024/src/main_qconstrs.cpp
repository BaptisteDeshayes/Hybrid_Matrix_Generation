
//include the libraries and the header files
#include <iostream>
#include <cmath>
#include <string>
#include <fstream>
#include <stdlib.h>
#include <vector>
using namespace std;
#include <time.h>

#include "parameters.h"
#include "qinstance.h"

//include global variables
#include "globalvariables.h"

//start main.
int main(int argc, char** argv) {
	//ARGV list:
	//0: executable
	//1: source .txt filename
	//2: output .txt filename


	char* input_name  = argv[1];
	char* output_name = argv[2];
	char c = argv[3][0];//specifies type of additional constraints:
			//c='N'(no), or 'A' (all), or 'L'(lower ineqs only).

	qinstance pb(input_name);

	pb.rewrite_qconstrs(output_name, c);

	return 0;
}//end main.


//end main
