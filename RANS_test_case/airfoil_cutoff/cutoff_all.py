import numpy as np

file_list= ['naca6412_inverted_aoa-15.pgm', 'naca6412_inverted_aoa-20.pgm', 'naca6412_inverted_aoa-25.pgm', 
            'naca6412_inverted_aoa-30.pgm', 'naca6412_inverted_aoa-60.pgm', 'naca6412_inverted_aoa+20.pgm', 
            'naca6412_inverted_aoa+25.pgm', 'naca6412_inverted_aoa+30.pgm', 'naca6412_inverted_aoa+60.pgm']
#fn_in  = 'sc20412.pgm'
#fn_out = 'sc20412_cut.pgm'
wall_thickness = 30  # number of zero‐pixel layers to keep around the foil

for fn_in in file_list:

    fn_out = fn_in[:-4]+'_cut.pgm'
# 1) Read header + data
    with open(fn_in) as f:
        header = []
        while len(header) < 3:
            line = f.readline()
            if not line.startswith('#'):
                header.append(line.strip())
        magic, dims, maxval = header
        assert magic == 'P2'
        w, h = map(int, dims.split())
        maxval = int(maxval)
        data = f.read().split()
        arr  = np.array(data, int).reshape((h, w))

# 2) Look only in the true interior (skip the outermost wall_thickness pixels)
    int_slice = (slice(wall_thickness, -wall_thickness), slice(wall_thickness, -wall_thickness))
    interior  = arr[int_slice]

# 3) Find which interior rows/cols have any >0
    nz_rows = np.any(interior > 0, axis=1)
    nz_cols = np.any(interior > 0, axis=0)

    if nz_rows.any():
        i0 = np.argmax(nz_rows)
        i1 = len(nz_rows) - np.argmax(nz_rows[::-1]) - 1
        r0 = i0       + wall_thickness
        r1 = i1 + 1   + wall_thickness  # +1 because slice end is exclusive
    else:
        r0, r1 = 0, h

    if nz_cols.any():
        j0 = np.argmax(nz_cols)
        j1 = len(nz_cols) - np.argmax(nz_cols[::-1]) - 1
        c0 = j0       + wall_thickness
        c1 = j1 + 1   + wall_thickness
    else:
        c0, c1 = 0, w

# 4) Crop and write back out, preserving maxval
    cropped = arr[r0:r1, c0:c1]

# 4.1) Pad with zeros so there’s a gap of `wall_thickness` pixels
# pad_width is ((top,bottom),(left,right))
    padded = np.pad(cropped,
                    pad_width=((wall_thickness, wall_thickness),
                           (wall_thickness, wall_thickness)),
                mode='constant',
                constant_values=0)

# 4.2) Now draw your 1-pixel‐thick walls on that padded array:

# top wall   (fixed)   = 3
    padded[0, :] = 3
# bottom wall(fixed)   = 3
    padded[-1, :] = 3
# left wall  (inflow)  = 1
    padded[:, 0] = 1
# right wall (outflow) = 2
    padded[:, -1] = 2


    h2, w2 = padded.shape

# 5) Write it out
    h2, w2 = padded.shape
    with open(fn_out, 'w') as f:
        f.write('P2\n')
        f.write(f'#cut off from {fn_in}\n')
        f.write(f'{w2} {h2}\n')
        f.write(f'{maxval}\n')
        for row in padded:
            f.write(' '.join(map(str,row)) + '\n')
