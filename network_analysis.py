import networkx as nx
import pandas as pd


def generate_network(dataframe):
    G = nx.Graph()
    if dataframe is None or dataframe.empty:
        return G
    for _, row in dataframe.iterrows():
        u = str(row["preferredName_A"]).strip()
        v = str(row["preferredName_B"]).strip()
        w = float(row.get("score", 1.0))
        if u and v and u != v:
            if G.has_edge(u, v):
                if w > G[u][v]["weight"]:
                    G[u][v]["weight"] = w
            else:
                G.add_edge(u, v, weight=w)
    return G


def get_centralities(network_graph):
    nodes = sorted(list(network_graph.nodes()))
    if not nodes:
        return pd.DataFrame(
            columns=["Protein", "Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]
        )

    deg = nx.degree_centrality(network_graph)
    betw = nx.betweenness_centrality(network_graph)
    close = nx.closeness_centrality(network_graph)
    try:
        eigen = nx.eigenvector_centrality(network_graph, max_iter=1000, weight="weight")
    except Exception:
        eigen = {n: 0.0 for n in nodes}
    pr = nx.pagerank(network_graph, weight="weight")

    rows = []
    for n in nodes:
        rows.append({
            "Protein": n,
            "Degree": round(deg.get(n, 0.0), 4),
            "Betweenness": round(betw.get(n, 0.0), 4),
            "Closeness": round(close.get(n, 0.0), 4),
            "Eigenvector": round(eigen.get(n, 0.0), 4),
            "PageRank": round(pr.get(n, 0.0), 4),
        })
    return pd.DataFrame(rows)