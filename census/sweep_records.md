# Original sweep records

The four nonoverlapping completed collision runs are indexed by the prime at the left of the gap. Each corresponding terminal summary is transcribed in **terminal_summaries.txt**. The largest composite diameter needed anywhere in these ranges is 904.

| Left-prime range | Completed chunks | Smooth integers scanned | Nearby equal-factor pairs tested | Collision gaps | Repeated pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| [2, 10^12) | 932 | 2,295,511,139 | 24,235,854 | 1,375 | 1,376 |
| [10^12, 10^13) | 8,382 | 10,681,894,064 | 55,073,023 | 593 | 593 |
| [10^13, 10^14) | 9,736 | 58,750,882,308 | 176,593,592 | 864 | 864 |
| [10^14, 10^15) | 13,097 | 302,632,623,204 | 492,557,714 | 1,048 | 1,048 |

The combined CSV for [2, 10^13) supplies the first 1,968 gaps in the compact witness file. The two later decade CSVs supply the other 1,912. An overlapping pair of files labelled [10^13, 10^15) records an earlier partial run, ending after 126 of 14,407 chunks. All its 206 listed triples of left prime, right prime, and repeated largest factor occur in the completed census. They add no new cases.

The final entry in **terminal_summaries.txt** is a separate ordinary-Grimm Hall search on [10^12, 10^15). Its 14,831,013 windows and zero Hall failures concern arbitrary prime representatives. The optimal-repair count in the manuscript comes from the collision sweeps and the verified assignments.
