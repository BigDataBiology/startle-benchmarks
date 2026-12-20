"""Both parts of the benchmark graph (bench/jug_tools.py and
bench/jug_startle.py), which share one Jug store: for `jug status` and
`jug cleanup` (`pixi run status`, `pixi run cleanup`). Cleaning up the store
with one part alone would delete the other's results.
"""

from bench import graph

tools = graph.tools()
summary = graph.startle()
