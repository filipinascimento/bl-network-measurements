import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import igraph as ig
import jgf

APP = Path(__file__).resolve().parents[1] / "main.py"


def invoke(graphs, **options):
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        jgf.igraph.save(graphs, str(root / "network.json.gz"), compressed=True)
        (root / "config.json").write_text(json.dumps(dict(network="network.json.gz", **options)))
        result = subprocess.run([sys.executable, str(APP), "config.json"], cwd=temp,
                                text=True, capture_output=True)
        output = root / "output" / "network.json.gz"
        if not output.exists():
            return result, []
        # Undefined metrics must not emit nonstandard JSON tokens.
        def invalid(token):
            raise AssertionError("Invalid JSON token: " + token)
        with gzip.open(output, "rt") as stream:
            json.load(stream, parse_constant=invalid)
        return result, jgf.igraph.load(str(output), compressed=True)


class TestApp(unittest.TestCase):
    def runApp(self, graphs, **options):
        result, output = invoke(graphs, **options)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return output

    def test_edgeless_and_directed_fully_connected_graphs(self):
        graphs = [ig.Graph(n=4), ig.Graph.Full(3, directed=True)]
        empty, full = self.runApp(graphs)
        self.assertEqual(empty["RichClubCoefficient"], 0)
        self.assertEqual(empty.vs["Degree"], [0] * 4)
        self.assertNotIn("Avg. ClusteringCoefficient", empty.attributes())
        self.assertEqual(full["RichClubCoefficient"], 1)
        self.assertEqual(full.vs["InDegree"], [2] * 3)
        self.assertEqual(full.vs["OutDegree"], [2] * 3)

    def test_rich_club_ignores_loops_and_parallel_edges(self):
        graph = ig.Graph(n=2, edges=[(0, 0), (0, 1), (0, 1)])
        result, = self.runApp(graph)
        self.assertEqual(result["RichClubCoefficient"], 1)
        self.assertEqual(result.ecount(), 3)

    def test_weighted_community_and_null_model_graphs(self):
        graphs = [ig.Graph.Full(3), ig.Graph(n=3, edges=[(0, 1), (1, 2)])]
        for graph in graphs:
            graph.es["weight"] = [1] * graph.ecount()
            graph.vs["Community"] = [0, 0, 1]
        graphs[1]["null-models"] = True
        results = self.runApp(graphs, richClubPercentage=80)
        self.assertEqual(len(results), 2)
        self.assertTrue(results[1]["null-models"])
        for result in results:
            self.assertIn("Strength", result.vertex_attributes())
            self.assertIn("ParticipationCoeff", result.vertex_attributes())
            self.assertIn("Modularity", result.attributes())

    def test_percentile_validation(self):
        proc, output = invoke(ig.Graph.Full(3), richClubPercentage="unknown")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("richClubPercentage must be a percentile between 0 and 100", proc.stdout)
        self.assertFalse(output)
