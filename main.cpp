#include <iostream>

#include "Instance.h"
#include "Problem.h"

using namespace std;

int main(int argc, char**argv){

    string fileName;
    double timeLimit;
    int algorithm;
	int lp;
	int nEdgeScenario;
    char*fileOutput;
	// R3.5, optional 7th argument: 1 = one cut for every violated scenario, 0 (default) = one cut per separation
	int multiCut = 0;
    if(argc == 7 || argc == 8){
        fileName = argv[1];
        timeLimit = atof(argv[2]);
        algorithm = atoi(argv[3]);
	    lp = atoi(argv[4]);
	    nEdgeScenario = atoi(argv[5]);
        fileOutput = argv[6];
	    if(argc == 8)
		    multiCut = atoi(argv[7]);
    }
    else{
        cout << "Wrong number of parameter" << endl;
        return 1;
    }
	if(nEdgeScenario <= 0){
		cout << "At least one edge per scenario" << endl;
		return 1;
	}
	if(algorithm == 1 && lp == 1){
		cout << "Jump this combination" << endl;
		return 1;
	}

	cout << "fileName: " << fileName << endl;
    Instance instance(fileName);
    Problem problem(instance, algorithm, nEdgeScenario);
	problem.multiCut = (multiCut != 0);

	if(nEdgeScenario > problem.nVertex){
		cout << "Maybe, too many edge per scenario" << endl;
		return 1;
	}

	int mstSol = problem.runKruskal();
	problem.buildBulkInstance();
	// problem.writeInstanceFile();
	// exit(1);
	double sProp = (double) nEdgeScenario/problem.nVertex;
	problem.outputLine = fileName + "\t" + to_string(problem.nVertex) + "\t" + to_string(problem.nEdge) + "\t"
			+ to_string(problem.nScenario) + "\t" + to_string(nEdgeScenario) + "\t" + to_string(sProp) +
			"\t" + to_string(mstSol) + "\t";

    if(algorithm == 0){
        problem.outputLine += "COMP\t" + to_string(lp)+"\t";
	    problem.runFlowModel(timeLimit, lp);
    }
    if(algorithm >= 2){
		// with multiCut the name gets the suffix "-mc" (e.g. B-span-supp-mc): the columns do not change
		const string mc = problem.multiCut ? "-mc" : "";
	    if(algorithm == 2)
		    problem.outputLine += "B-LP-flow" + mc + "\t" + to_string(lp)+"\t";    // B-LP on the flow formulation (Section 4.2)
	    if(algorithm == 3)
		    problem.outputLine += "B-span" + mc + "\t" + to_string(lp)+"\t";
	    if(algorithm == 4)
		    problem.outputLine += "B-flow" + mc + "\t" + to_string(lp)+"\t";
		if(algorithm == 5)
			problem.outputLine += "B-LP-span" + mc + "\t" + to_string(lp)+"\t";   // B-LP on the spanning tree formulation (11)
		if(algorithm == 6)
			problem.outputLine += "B-span-supp" + mc + "\t" + to_string(lp)+"\t";       // B-span, max-flow network on the support of xBar
		if(algorithm == 7)
			problem.outputLine += "B-LP-span-full" + mc + "\t" + to_string(lp)+"\t";    // B-LP-span, max-flow network on all the edges
		if(algorithm == 8)
			problem.outputLine += "B-flow-supp" + mc + "\t" + to_string(lp)+"\t";       // B-flow, max-flow network on the support of zVal
		if(lp)
			problem.linearRelaxation(timeLimit);
		else
			problem.runBenders(timeLimit);
    }

    problem.output.open(fileOutput, ios_base::app);
    if(problem.output.is_open()){
        problem.output << problem.outputLine << endl;
        problem.output.close();
    }
    return 0;
}
