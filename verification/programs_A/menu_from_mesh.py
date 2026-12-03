# Extract the menu (one piece per triangle: gradient g and price pi) from the output file of envelope_mesh.py,
# in the format read by certify_menu.py.  Usage: python menu_from_mesh.py envmesh.npz menu.npz
import sys
import numpy as np
d = np.load(sys.argv[1])
np.savez(sys.argv[2], Q=d['g'], T=d['pi'])
