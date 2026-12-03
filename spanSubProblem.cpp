//
// B-LP on the spanning tree formulation (11) (algorithm 5).
//

#include "Problem.h"

#include <lemon/preflow.h>

using namespace std;

// Builds problem (11) for every scenario.
void Problem::buildSpanSubProblems(){

	// GRBModel has no move constructor: if the vector reallocated, the models already built would be copied and
	// the GRBVar and GRBConstr handles stored in spanX and spanAct would refer to the destroyed copies.
	spanSub.reserve(nScenario);
	spanSafe.resize(nScenario);
	spanX.resize(nScenario);
	spanAct.resize(nScenario);
	secPool.resize(nScenario);
	spanCutLam.assign(nEdge, 0.0);
	for(int i = 0; i < nScenario; i++){
		spanSub.emplace_back(env);
		buildSpanSubProblem(i);
	}
}

// Problem (11) for scenario i, as a feasibility system in x:
//   sum_{e in E^i} x_e = n - 1                                  (constraint "Card")
//   x_e <= zVal_e                     for e in E^i              (constraints "Act", right-hand side set at each separation)
//   sum_{e in E^i(S)} x_e <= |S| - 1  for S subset of V         (subtour constraints, added by separateSubtour)
//   x >= 0
// Constraint order in the model: Act (in the order of spanSafe[i]), then Card, then the subtour constraints.
// separateSpanLP relies on this order to read the Farkas ray.
void Problem::buildSpanSubProblem(int i){

	GRBModel& m = spanSub[i];

	for(auto& e : edges)
		if(!scenarioUnsafeEdge[i].count(e.id))
			spanSafe[i].push_back(e.id);

	for(int e : spanSafe[i])
		spanX[i].push_back(m.addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS, "x_" + to_string(e)));
	m.update();

	for(size_t j = 0; j < spanSafe[i].size(); j++)
		spanAct[i].push_back(m.addConstr(spanX[i][j] <= 0.0, "Act_" + to_string(spanSafe[i][j])));
	GRBLinExpr card = 0;
	for(auto& x : spanX[i])
		card += x;
	m.addConstr(card == nVertex - 1, "Card");

	m.set(GRB_IntParam_OutputFlag, 0);
	m.set(GRB_IntParam_Threads, 1);
	m.set(GRB_IntParam_InfUnbdInfo, 1);
	m.update();
}

// Exact separation of the subtour constraints at xBar for scenario i (Padberg and Wolsey, 1983).
// With d_v = 2 - xBar(delta(v)),  |S| - xBar(E(S)) = (sum_{v in S} d_v + xBar(delta(S))) / 2,
// so S violates its subtour constraint if and only if sum_{v in S} d_v + xBar(delta(S)) < 2.
// For a vertex k forced into S, the minimum of sum_{v in S} d_v + xBar(delta(S)) is a minimum s-t cut:
// S is the source side, arc v->t has capacity d_v if d_v > 0 (paid if v is in S), arc s->v has capacity -d_v if d_v < 0
// (paid if v is not in S), and each edge of the support gives two arcs of capacity xBar_e.
// Cut value = sum_{v in S} d_v + xBar(delta(S)) - c, with c = sum_{v: d_v < 0} d_v.
// Vertices k = 0..n-2 are taken in order: k is forced into S (s->k of capacity big) and the vertices already taken
// are forced out of S (v->t of capacity big), since the sets that contain them have already been examined.
// The last vertex is skipped: S = {n-1} gives |S| - xBar(E(S)) = 1. n - 1 max-flow problems in all.
// Every violated set not yet in the pool is added to the model. Returns the number of subtour constraints added.
// The network has the arcs of the edges in the support of xBar only (xBar_e > 1e-9). With spanFullNet (algorithm 7)
// it has the arcs of all the edges of the graph, as the network of B-span (findMaxPossibleValue): the other edges
// give arcs of capacity 0, so the cuts do not change, only the cost of the max-flow.
int Problem::separateSubtour(int i, const vector<double>& xBar){

	const vector<int>& safe = spanSafe[i];

	ListDigraph g;
	vector<ListDigraph::Node> node(nVertex);
	for(int v = 0; v < nVertex; v++)
		node[v] = g.addNode();
	ListDigraph::Node s = g.addNode();
	ListDigraph::Node t = g.addNode();
	ListDigraph::ArcMap<double> cap(g);

	// xBar_e = 0 for the edges that are not in scenario i
	vector<double> d(nVertex, 2.0);
	double total = 0.0;
	for(int e = 0; e < nEdge; e++){
		double x = xBar[e] > 1e-9 ? xBar[e] : 0.0;
		if(x == 0.0 && !spanFullNet)
			continue;
		int u = edges[e].u, v = edges[e].v;
		d[u] -= x;
		d[v] -= x;
		cap[g.addArc(node[u], node[v])] = x;
		cap[g.addArc(node[v], node[u])] = x;
		total += 2*x;
	}

	vector<ListDigraph::Arc> arcIn(nVertex), arcOut(nVertex);
	vector<double> capIn(nVertex), capOut(nVertex);
	double c = 0.0;
	for(int v = 0; v < nVertex; v++){
		capIn[v] = max(0.0, -d[v]);
		capOut[v] = max(0.0, d[v]);
		arcIn[v] = g.addArc(s, node[v]);
		arcOut[v] = g.addArc(node[v], t);
		cap[arcIn[v]] = capIn[v];
		cap[arcOut[v]] = capOut[v];
		c += min(0.0, d[v]);
		total += fabs(d[v]);
	}
	// larger than any finite cut
	const double big = total + 1.0;

	int nAdded = 0;
	vector<char> inS(nVertex);
	for(int k = 0; k < nVertex - 1; k++){
		cap[arcIn[k]] = big;

		auto start = chrono::steady_clock::now();
		Preflow<ListDigraph, ListDigraph::ArcMap<double>> preflow(g, cap, s, t);
		preflow.runMinCut();
		double minSlack = 0.5*(preflow.flowValue() + c);    // min over S containing k of |S| - xBar(E(S))
		nMaxFlow++;
		maxFlowTime += chrono::duration<double>(chrono::steady_clock::now() - start).count();

		if(minSlack < 1.0 - secTol){
			vector<int> S;
			for(int v = 0; v < nVertex; v++){
				inS[v] = preflow.minCut(node[v]);
				if(inS[v])
					S.push_back(v);
			}
			if(secPool[i].insert(S).second){
				GRBLinExpr lhs = 0;
				for(size_t j = 0; j < safe.size(); j++)
					if(inS[edges[safe[j]].u] && inS[edges[safe[j]].v])
						lhs += spanX[i][j];
				spanSub[i].addConstr(lhs <= (double) S.size() - 1, "SEC_" + to_string(nSecAdded));
				nSecAdded++;
				nAdded++;
			}
		}

		cap[arcIn[k]] = capIn[k];
		cap[arcOut[k]] = big;
	}
	return nAdded;
}

// Separation of a feasibility cut for scenario i at zVal (B-LP on (11)).
// Problem (11) is solved by row generation: while the restricted LP is feasible, the subtour constraints violated by
// its solution are added. If none is violated, the scenario is satisfied. If the restricted LP becomes infeasible,
// the cut comes from its Farkas ray, as in the B-LP of the assignment problem; with 0 on the subtour constraints
// not yet added, the ray is a ray of the complete LP too, so the cut is valid.
// The ray is scaled so that the multiplier of Card is -1: the multipliers mu_e of Act and mu_S of the subtour
// constraints then form a solution of the dual (13), and the cut reads
//   sum_{e in E^i} mu_e z_e >= n - 1 - sum_S (|S| - 1) mu_S.
// The scaling does not depend on the sign convention of FarkasDual.
// The cut is written in spanCutLam and spanCutRhs. The subtour constraints stay in the model for the next calls,
// since they do not depend on zVal.
bool Problem::separateSpanLP(int i, const vector<double>& zVal){

	GRBModel& m = spanSub[i];
	const vector<int>& safe = spanSafe[i];
	const int nSafe = (int) safe.size();

	vector<double> rhsAct(nSafe);
	for(int j = 0; j < nSafe; j++)
		rhsAct[j] = max(0.0, zVal[safe[j]]);
	m.set(GRB_DoubleAttr_RHS, spanAct[i].data(), rhsAct.data(), nSafe);

	vector<double> xBar(nEdge, 0.0);
	while(true){
		m.optimize();
		int status = m.get(GRB_IntAttr_Status);
		if(status == GRB_INF_OR_UNBD){
			m.set(GRB_IntParam_DualReductions, 0);
			m.optimize();
			status = m.get(GRB_IntAttr_Status);
		}
		if(status == GRB_INFEASIBLE)
			break;
		if(status != GRB_OPTIMAL)
			throw runtime_error("span subproblem " + to_string(i) + ": status " + to_string(status));

		double* x = m.get(GRB_DoubleAttr_X, spanX[i].data(), nSafe);
		for(int j = 0; j < nSafe; j++)
			xBar[safe[j]] = x[j];
		delete[] x;
		if(separateSubtour(i, xBar) == 0)
			return false;
	}

	int nCon = m.get(GRB_IntAttr_NumConstrs);
	GRBConstr* cons = m.getConstrs();
	double* farkas = m.get(GRB_DoubleAttr_FarkasDual, cons, nCon);
	double* rhs = m.get(GRB_DoubleAttr_RHS, cons, nCon);

	const double scale = -farkas[nSafe];                          // multiplier of Card
	if(fabs(scale) < 1e-12){
		delete[] cons; delete[] farkas; delete[] rhs;
		throw runtime_error("span subproblem " + to_string(i) + ": Farkas ray with zero multiplier on Card");
	}

	// tiny negative multipliers (numerical noise) are set to 0: this only weakens the cut
	fill(spanCutLam.begin(), spanCutLam.end(), 0.0);
	for(int j = 0; j < nSafe; j++)
		spanCutLam[safe[j]] = max(0.0, farkas[j]/scale);
	spanCutRhs = nVertex - 1;
	for(int con = nSafe + 1; con < nCon; con++)
		spanCutRhs -= max(0.0, farkas[con]/scale) * rhs[con];

	delete[] cons; delete[] farkas; delete[] rhs;
	return true;
}

// The same cut for the branch-and-cut (BendersCut.cpp), written in expr as expr >= 0.
bool Problem::buildFeasCutSpanLP(int i, vector<double>& zVal){

	if(!separateSpanLP(i, zVal))
		return false;
	for(int e = 0; e < nEdge; e++)
		if(spanCutLam[e] > 1e-9)
			expr += spanCutLam[e] * getZ(e);
	expr -= spanCutRhs;
	return true;
}
