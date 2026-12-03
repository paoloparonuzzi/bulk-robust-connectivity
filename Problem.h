//
// Created by Paolo on 26/04/2022.
//

#ifndef BULKROBUSTMATCH_PROBLEM_H
#define BULKROBUSTMATCH_PROBLEM_H

#include <gurobi_c++.h>
#include <vector>
#include <unordered_set>
#include <fstream>
#include <map>
#include <bits/stdc++.h>
#include <random>
#include <lemon/list_graph.h>
#include "Instance.h"

using namespace lemon;

struct Edge{
    Edge(int idd, int uu, int ww, double ccost);
	int id;
    int u;
    int v;
    double cost;
};

// Max-flow network of B-span restricted to the support of xBar (algorithm 6), built for one scenario by spanGreedy.
// Nodes 0..n-1 are the vertices, node n is s and node n+1 is t, as in lemon_graph_1.
struct SupportNet{
	ListDigraph g;
	ListDigraph::ArcMap<double> cap;
	std::vector<ListDigraph::Node> node;
	std::vector<ListDigraph::Arc> arcIn, arcOut;                // s->v and v->t
	std::vector<std::vector<std::pair<int, int>>> suppAdj;      // (neighbour, edge) of the edges with xBar_e != 0
	explicit SupportNet(int n);
};

struct Problem{

    // Problem data and constructor
    int nVertex;
    int nEdge;
    int nScenario;
	int algorithm;
	// Variants that only change the max-flow network (R1.6). They run as algorithm 3, 5 and 4:
	// algorithm 6 = B-span with the network restricted to the support of xBar (spanSupportNet),
	// algorithm 7 = B-LP-span with the network on all the edges of the graph (spanFullNet),
	// algorithm 8 = B-flow with the network restricted to the support of zVal (flowSupportNet).
	bool spanSupportNet;
	bool spanFullNet;
	bool flowSupportNet;
	// max-flow problems solved by the separation (algorithms 3 to 8) and time spent in them (seconds)
	long nMaxFlow;
	double maxFlowTime;
	int nEdgeScenario;
	int instSeed;
	double tol;
	std::default_random_engine rng;

    std::vector<Edge> edges;
    std::map<std::pair<int, int>, int> edgeMap;
    int edgeIndex(int u, int v);
    void printEdge(int e);
	std::vector<std::unordered_set<int>> scenarioUnsafeEdge;
	std::vector<std::unordered_set<int>> adj;
	std::vector<int> orderedScenario;
	std::vector<int> destination;

    GRBEnv env;

    explicit Problem(Instance& instance, int v_algorithm, int v_nMaxEdge);
    void buildBulkInstance();
	void writeInstanceFile();
	double myGoldberg(int t, const std::vector<double>& zVal, int i);
	void buildFlowSupportNet(int i, const std::vector<double>& zVal);
	double myGoldbergSupport(int t);

    // functions to solve MST
    std::vector<int> parent;
	std::vector<int> rank;
	int find(int i);
	void unite(int x, int y);
	int runKruskal();

	// functions to build and solve compact model
	GRBModel flowModel = GRBModel(env);
	GRBVar getZc(int e);
	GRBVar getFlowF(int u, int v, int t, int i);
	void buildFlowModel(double timeLimit, int lp);
	void solveFlowModel();
	// void printCompactModelSolution();
	void runFlowModel(double timeLimit, int lp);

    // functions to build and solve decomposition method
    int nAddedCut;
	double callbackTime;
	// R3.5: false = one cut per separation, for the first violated scenario (as in the paper);
	// true = one cut for every violated scenario (optional 7th command line argument)
	bool multiCut = false;
	GRBModel masterModel = GRBModel(env);
	std::vector<std::vector<GRBModel>> modelFlowSub;
	GRBVar getZ(int e);
	GRBVar getSubF(int i, int t, int u, int v);
	GRBVar getSubFlowZ(int i, int t, int eId);
	GRBLinExpr expr;
	std::vector<GRBLinExpr> exprVec;
	void buildFlowSubProblem(int i, int t);
	bool gurobiFeasibilityCut(int i, std::vector<double>& zVal);
	double myGoldberdAux();
	double findMaxPossibleValue(int eId, std::vector<double>& xBar, std::vector<double>& zVal, int i);
	double findMaxPossibleValueSupport(int eId, std::vector<double>& xBar, std::vector<double>& zVal, SupportNet& net);
	void spanGreedy(int i, std::vector<double>& zVal, std::vector<double>& xBar);
	bool buildContFeasibilityCut(int i, std::vector<double>& zVal);
	void dfs(int v, int i, std::vector<double>& zVal, int countComp);
	bool buildIntFeasibilityCut(int i, std::vector<double>& zVal);
    void runBenders(double timeLimit);

	std::vector<int> visited;
	std::unordered_set<int> component;
	std::vector<std::unordered_set<int>> components;

	// B-LP on the spanning tree formulation (11) (algorithm 5): one LP per scenario, solved by Gurobi with the
	// subtour constraints added by row generation and separated exactly with max-flow (spanSubProblem.cpp)
	std::vector<GRBModel> spanSub;
	std::vector<std::vector<int>> spanSafe;                  // safe edges of scenario i
	std::vector<std::vector<GRBVar>> spanX;                  // x_e of spanSafe[i][j]
	std::vector<std::vector<GRBConstr>> spanAct;             // x_e <= zVal_e of spanSafe[i][j]
	std::vector<std::set<std::vector<int>>> secPool;         // vertex sets S already added for scenario i
	std::vector<double> spanCutLam;                          // cut  sum_e spanCutLam_e z_e >= spanCutRhs
	double spanCutRhs;
	double secTol;                                           // S is violated if xBar(E(S)) > |S| - 1 + secTol
	int nSecAdded;                                           // subtour constraints added to the subproblems
	void buildSpanSubProblems();
	void buildSpanSubProblem(int i);
	int separateSubtour(int i, const std::vector<double>& xBar);
	bool separateSpanLP(int i, const std::vector<double>& zVal);
	bool buildFeasCutSpanLP(int i, std::vector<double>& zVal);

	// functions to build and solve linear relaxations
	void linearRelaxation(double timeLimit);
	GRBModel lpModel = GRBModel(env);
	GRBVar getZlp(int e);

    // output
    std::ofstream output;
    std::string outputLine;

	// LEMON
	ListDigraph lemon_graph;
	std::vector<ListDigraph::Node> lemon_nodes;
	std::vector<ListDigraph::Arc> lemon_arcs;
	ListDigraph::ArcMap<double> lemon_capacity;
	std::vector<bool> cut;

	ListDigraph lemon_graph_1;
	std::vector<ListDigraph::Node> lemon_nodes_1;
	std::vector<ListDigraph::Arc> lemon_arcs_1;
	ListDigraph::ArcMap<double> lemon_capacity_1;
	std::vector<bool> cut_1;

	// network of B-flow restricted to the support of zVal (algorithm 8), built for one scenario by buildFlowSupportNet
	ListDigraph flowNet;
	ListDigraph::ArcMap<double> flowNetCap;
	std::vector<ListDigraph::Node> flowNetNode;

};

#endif //BULKROBUSTMATCH_PROBLEM_H