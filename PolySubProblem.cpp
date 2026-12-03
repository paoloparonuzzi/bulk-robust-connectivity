//
// Created by Paolo on 19/07/2023.
//

#include "Problem.h"

#include <lemon/preflow.h>

using namespace std;

void Problem::dfs(int v, int i, std::vector<double>& zVal, int countComp){
	component.insert(v);
	visited[v] = countComp;
	for(auto u : adj[v]){
		int e = edgeIndex(u, v);
		if(!visited[u] && !scenarioUnsafeEdge[i].count(e) && zVal[e] > 0.5)
			dfs(u, i, zVal, countComp);
	}
}

bool Problem::buildIntFeasibilityCut(int i, std::vector<double>& zVal){

	if(algorithm == 4){
		shuffle(destination.begin(), destination.end(), rng);
		if(flowSupportNet)
			buildFlowSupportNet(i, zVal);
		for(int t : destination){
			double maxFlow = flowSupportNet ? myGoldbergSupport(t) : myGoldberg(t, zVal, i);
			if(maxFlow < 1 - tol){
				for(auto e : edges){
					if(!scenarioUnsafeEdge[i].count(e.id)){
						if(cut[e.u] && !cut[e.v] || cut[e.v] && !cut[e.u])
							expr += getZ(e.id);
					}
				}
				expr -= 1;
				return true;
			}
		}
	}

	if(algorithm == 3){
		components.clear();
		for(int v = 0; v < nVertex; v++)
			visited[v] = 0;

		int nComponent = 0;
		for(int v = 0; v < nVertex; v++){
			if(!visited[v]){
				component.clear();
				nComponent++;
				dfs(v, i, zVal, nComponent);
				components.push_back(component);
			}
		}

		if(nComponent > 1){
			for(auto e: edges){
				if(visited[e.u] != visited[e.v] && !scenarioUnsafeEdge[i].count(e.id))
					expr += getZ(e.id);
			}
			expr -= (nComponent - 1);
			return true;
		}
	}
	return false;
}

double Problem::findMaxPossibleValue(int eId, vector<double>& xBar, vector<double>& zVal, int i){

	// double alpha = nVertex - 1;

	vector<double> d(nVertex, 2.0);
	for(int v=0; v<nVertex; v++){
		for(auto u : adj[v])
			d[v] -= xBar[edgeIndex(u,v)];
	}

	for(int e = 0; e < nEdge; e++){
		lemon_capacity_1[lemon_arcs_1[e]] = xBar[e];
		lemon_capacity_1[lemon_arcs_1[e + nEdge]] = xBar[e];
	}
	for(int e = 2*nEdge; e < 2*nEdge + nVertex; e++){
		if(d[e - 2*nEdge] > 0)
			lemon_capacity_1[lemon_arcs_1[e]] = d[e - 2*nEdge];
		else
			lemon_capacity_1[lemon_arcs_1[e]] = 0;

	}
	for(int e = 2*nEdge + nVertex; e < 2*nEdge + 2*nVertex; e++){
		if(d[e - (2*nEdge + nVertex)] < 0)
			lemon_capacity_1[lemon_arcs_1[e]] = -d[e - (2*nEdge + nVertex)];
		else
			lemon_capacity_1[lemon_arcs_1[e]] = 0;
	}

	// forbid scenario edges
	for(auto e: scenarioUnsafeEdge[i]){
		lemon_capacity_1[lemon_arcs_1[e]] = 0;
		lemon_capacity_1[lemon_arcs_1[e + nEdge]] = 0;
	}
	// make infinity arcs of current edge
	lemon_capacity_1[lemon_arcs_1[eId]] = DBL_MAX;
	lemon_capacity_1[lemon_arcs_1[eId+nEdge]] = DBL_MAX;
	lemon_capacity_1[lemon_arcs_1[2*nEdge + nVertex + edges[eId].v]] = DBL_MAX;

	double c = 0;
	for(int v = 0; v < nVertex; v++)
		if(d[v] < 0)
			c += d[v];

	double maxFlow = myGoldberdAux();
	double alpha = -1 + 0.5*(c+maxFlow);

	if(alpha <= zVal[eId] + tol){
		for(int v = 0; v < nVertex; v++)
			if(!cut_1[v])
				unite(edges[eId].u, v);
	}

	return min(alpha, zVal[eId]);
}

// The same computation as findMaxPossibleValue, on the network restricted to the support of xBar (algorithm 6).
// In findMaxPossibleValue every edge of the graph gives two arcs, of capacity xBar_e, and the vector d is computed on
// all the edges: the edges with xBar_e = 0 give arcs of capacity 0, which carry no flow and do not change the minimum
// cut. Here the network net only has the arcs of the edges with xBar_e != 0, and d is computed on them.
// The arcs of eId are added with infinite capacity; after the max-flow they keep capacity xBar_eId, or are removed if
// xBar_eId = 0. The edges never leave the support, since xBar_e is not changed once it is set.
double Problem::findMaxPossibleValueSupport(int eId, vector<double>& xBar, vector<double>& zVal, SupportNet& net){

	vector<double> d(nVertex, 2.0);
	for(int v = 0; v < nVertex; v++)
		for(auto& ue : net.suppAdj[v])
			d[v] -= xBar[ue.second];

	for(int v = 0; v < nVertex; v++){
		net.cap[net.arcIn[v]] = d[v] > 0 ? d[v] : 0;
		net.cap[net.arcOut[v]] = d[v] < 0 ? -d[v] : 0;
	}

	// make infinity arcs of current edge
	const int u = edges[eId].u, w = edges[eId].v;
	ListDigraph::Arc a1 = net.g.addArc(net.node[u], net.node[w]);
	ListDigraph::Arc a2 = net.g.addArc(net.node[w], net.node[u]);
	net.cap[a1] = DBL_MAX;
	net.cap[a2] = DBL_MAX;
	net.cap[net.arcOut[w]] = DBL_MAX;

	double c = 0;
	for(int v = 0; v < nVertex; v++)
		if(d[v] < 0)
			c += d[v];

	auto start = chrono::steady_clock::now();
	Preflow<ListDigraph, ListDigraph::ArcMap<double>> preflow(net.g, net.cap, net.node[nVertex], net.node[nVertex + 1]);
	preflow.run();
	for(int v = 0; v < nVertex; v++)
		cut_1[v] = preflow.minCut(net.node[v]);
	double maxFlow = preflow.flowValue();
	nMaxFlow++;
	maxFlowTime += chrono::duration<double>(chrono::steady_clock::now() - start).count();

	double alpha = -1 + 0.5*(c+maxFlow);

	if(alpha <= zVal[eId] + tol){
		for(int v = 0; v < nVertex; v++)
			if(!cut_1[v])
				unite(u, v);
	}

	double val = min(alpha, zVal[eId]);
	if(val != 0){
		net.cap[a1] = val;
		net.cap[a2] = val;
		net.suppAdj[u].emplace_back(w, eId);
		net.suppAdj[w].emplace_back(u, eId);
	}
	else{
		net.g.erase(a1);
		net.g.erase(a2);
	}
	return val;
}

// Greedy of Section 4.1.2 for scenario i at zVal: computes xBar and leaves in parent the classes of the tight sets.
// Algorithm 3 solves every max-flow on the network of all the edges (findMaxPossibleValue), algorithm 6 on the
// network of the support of xBar (findMaxPossibleValueSupport). xBar must be 0 on entry.
void Problem::spanGreedy(int i, vector<double>& zVal, vector<double>& xBar){

	for(int v = 0; v < nVertex; v++){
		parent[v] = v;
		rank[v] = 0;
	}
	if(!spanSupportNet){
		for(auto e : edges)
			if(zVal[e.id] > tol && !scenarioUnsafeEdge[i].count(e.id))
				if(find(e.u) != find(e.v))
					xBar[e.id] = findMaxPossibleValue(e.id, xBar, zVal, i);
		return;
	}
	SupportNet net(nVertex);
	for(auto e : edges)
		if(zVal[e.id] > tol && !scenarioUnsafeEdge[i].count(e.id))
			if(find(e.u) != find(e.v))
				xBar[e.id] = findMaxPossibleValueSupport(e.id, xBar, zVal, net);
}

bool Problem::buildContFeasibilityCut(int i, vector<double>& zVal){

	if(algorithm == 4){
		shuffle(destination.begin(), destination.end(), rng);
		if(flowSupportNet)
			buildFlowSupportNet(i, zVal);
		for(int t : destination){
			double maxFlow = flowSupportNet ? myGoldbergSupport(t) : myGoldberg(t, zVal, i);
			if(maxFlow < 1 - tol){
				for(auto e : edges){
					if(!scenarioUnsafeEdge[i].count(e.id)){
						if(cut[e.u] && !cut[e.v] || cut[e.v] && !cut[e.u])
							expr += getZ(e.id);
					}
				}
				expr -= 1;
				return true;
			}
		}
	}
	if(algorithm == 3){
		vector<double> xBar(nEdge, 0);
		spanGreedy(i, zVal, xBar);
		double check = 0;
		for(auto e : edges){
			if(find(e.u) != find(e.v) && !scenarioUnsafeEdge[i].count(e.id)){
				expr += getZ(e.id);
				check += zVal[e.id];
			}
		}
		unordered_set<int> parentSet(parent.begin(), parent.end());
		int nComponent = (int) parentSet.size(); // parents.size();
		expr -= (nComponent - 1);
		if(check < nComponent - 1 - tol)
			return true;
		expr.clear(); // no violated cut: do not leave this inequality in expr for the next scenario/callback
	}
	return false;
}