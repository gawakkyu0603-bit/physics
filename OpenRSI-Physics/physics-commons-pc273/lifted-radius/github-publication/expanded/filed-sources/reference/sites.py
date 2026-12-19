"""Fixed pair of PC-273 #943. Coordinates (Re A, Im A, Re B, Im B).
SPDX-License-Identifier: Apache-2.0
"""
SITES = (
    (-1, -1,  0, -2), (3, 1, -1, 0), (-2,  3,  3, 3),
    (-3, -2,  1, -2), (-3, 1, 0, 2), (3, 3, -2, -3),
    (1, -1, 0, 1), (-2, 3, 1, 1), (0, -1, 2, 1),
    (-3, 1, -3, -3), (0, -3, -1, 2),
)
# Coordinates (a,c,d,t,r) in the chart with second diagonal coefficient -1.
CENTER = (759898502535778, 667693832246047, 293123448210557,
          238738176031432, 720647187049608)
SCALE = 10**15
