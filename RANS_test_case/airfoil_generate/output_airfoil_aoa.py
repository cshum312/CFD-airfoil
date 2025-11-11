import numpy as np
from matplotlib.path import Path
import os
from pathlib import Path as PathLib

def read_airfoil_dat(filename):
    coords = []
    with open(filename, 'r') as f:
        lines = f.readlines()
    
    # skip header and get coords
    for line in lines:
        line = line.strip()
        if line and not line.startswith('#') and not line.startswith('NASA'):
            parts = line.split()
            if len(parts) >= 2:
                try:
                    x, y = float(parts[0]), float(parts[1])
                    # only accept valid coords
                    if 0 <= x <= 1 and -1 <= y <= 1:
                        coords.append([x, y])
                except ValueError:
                    continue
    
    coords = np.array(coords)
    
    # find split point where x starts decreasing
    split_idx = None
    for i in range(1, len(coords)):
        if coords[i, 0] < coords[i-1, 0]:
            split_idx = i
            break
    
    if split_idx is None:
        split_idx = len(coords) // 2
    
    upper = coords[:split_idx]
    lower = coords[split_idx:]
    
    return upper, lower, coords

def rotate_airfoil(coords, angle_deg):
    # negate angle to account for y-flip in grid transformation
    angle_rad = np.radians(-angle_deg)
    cos_a = np.cos(angle_rad)
    sin_a = np.sin(angle_rad)
    
    # rotation matrix
    rotation_matrix = np.array([[cos_a, -sin_a],
                               [sin_a, cos_a]])
    
    # apply rotation
    rotated = coords @ rotation_matrix.T
    return rotated

def invert_airfoil(coords):
    inverted = coords.copy()
    inverted[:, 1] = -inverted[:, 1]  # flip y coords
    return inverted

def create_airfoil_pgm(airfoil_file, output_file, grid_width=400, grid_height=120, 
                      chord_pixels=80, domain_margins=(100, 80, 30, 30),
                      angle_deg=0, inverted=False, shorten_domain=False, 
                      resolution_scale=1):
    
    upper, lower, all_coords = read_airfoil_dat(airfoil_file)
    
    # apply resolution scaling to all dimensions
    scaled_grid_width = int(grid_width * resolution_scale)
    scaled_grid_height = int(grid_height * resolution_scale)
    scaled_chord_pixels = int(chord_pixels * resolution_scale)
    scaled_margins = tuple(int(m * resolution_scale) for m in domain_margins)
    
    # get original airfoil dimensions before rotation
    upper_orig, lower_orig, all_coords_orig = upper.copy(), lower.copy(), all_coords.copy()
    
    # apply inversion if requested
    if inverted:
        all_coords = invert_airfoil(all_coords)
        upper = invert_airfoil(upper)
        lower = invert_airfoil(lower)
    
    # calculate scale based on original chord length (before rotation)
    x_min_orig, x_max_orig = all_coords_orig[:, 0].min(), all_coords_orig[:, 0].max()
    original_chord_length = x_max_orig - x_min_orig
    
    if original_chord_length > 0:
        scale = scaled_chord_pixels / original_chord_length
    else:
        scale = 1
    
    # apply rotation for angle of attack
    if angle_deg != 0:
        all_coords = rotate_airfoil(all_coords, angle_deg)
        upper = rotate_airfoil(upper, angle_deg)
        lower = rotate_airfoil(lower, angle_deg)

    # get airfoil dimensions after transformations (for positioning)
    x_min, x_max = all_coords[:, 0].min(), all_coords[:, 0].max()
    y_min, y_max = all_coords[:, 1].min(), all_coords[:, 1].max()
    
    chord_length = x_max - x_min
    thickness = y_max - y_min

    # position airfoil in grid
    left_margin, right_margin, top_margin, bottom_margin = scaled_margins
    
    # adjust domain width if shortening is enabled
    if shorten_domain:
        # reduce both left and right margins by half to center the airfoil
        shortened_left = left_margin // 2
        shortened_right = right_margin // 2
        shortened_width = shortened_left + scaled_chord_pixels + shortened_right
        actual_grid_width = min(shortened_width, scaled_grid_width)
        airfoil_start_x = shortened_left
    else:
        actual_grid_width = scaled_grid_width
        airfoil_start_x = left_margin
    
    center_y = scaled_grid_height // 2
    
    # create grid with actual width
    grid = np.zeros((scaled_grid_height, actual_grid_width), dtype=int)
    
    # transform coords to grid space with uniform scaling
    def transform_coords(coords):
        # center the airfoil coordinate system
        centered_x = coords[:, 0] - (x_min + x_max) / 2
        centered_y = coords[:, 1] - (y_min + y_max) / 2
        
        # apply uniform scaling and flip y for grid coordinate system
        scaled_x = centered_x * scale + airfoil_start_x + scaled_chord_pixels / 2
        scaled_y = -centered_y * scale + center_y  # flip y here for grid coords
        
        return np.column_stack([scaled_x, scaled_y])
    
    upper_scaled = transform_coords(upper)
    lower_scaled = transform_coords(lower)
    
    # create closed airfoil path
    airfoil_path = np.vstack([upper_scaled, lower_scaled[::-1]])
    
    # fill airfoil using path
    path = Path(airfoil_path)
    x_grid, y_grid = np.meshgrid(np.arange(actual_grid_width), np.arange(scaled_grid_height))
    points = np.column_stack([x_grid.ravel(), y_grid.ravel()])
    inside = path.contains_points(points).reshape(scaled_grid_height, actual_grid_width)
    grid[inside] = 3  # solid boundary
    
    # set boundary conditions with sufficient distance from airfoil
    # calculate actual margins for boundary condition checks
    if shorten_domain:
        actual_left_margin = left_margin // 2
        actual_right_margin = right_margin // 2
    else:
        actual_left_margin = left_margin
        actual_right_margin = right_margin
    
    # top wall
    if top_margin >= 20:
        grid[0, :] = 3
    
    # bottom wall
    if bottom_margin >= 20:
        grid[-1, :] = 3
    
    # inflow (left)
    if actual_left_margin >= 20:
        grid[:, 0] = 1
    
    # outflow (right)
    if actual_right_margin >= 20:
        grid[:, -1] = 2
    
    # write pgm file
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    with open(output_file, 'w') as f:
        f.write("P2\n")
        f.write(f"# airfoil geometry from {os.path.basename(airfoil_file)}\n")
        if inverted:
            f.write(f"# inverted airfoil\n")
        if angle_deg != 0:
            f.write(f"# angle of attack: {angle_deg} degrees\n")
        f.write(f"{actual_grid_width} {scaled_grid_height}\n")
        f.write("3\n")
        
        for row in grid:
            f.write(" ".join(map(str, row)) + "\n")
    
    # print channel and airfoil dimensions
    print(f"\n{os.path.basename(airfoil_file)} (AoA: {angle_deg}°{' inverted' if inverted else ''}):")
    print(f"  Resolution scale: {resolution_scale}x")
    print(f"  Channel dimensions: {actual_grid_width} x {scaled_grid_height} pixels{' (shortened)' if shorten_domain else ''}")
    print(f"  Channel size: {actual_grid_width} (x-length) x {scaled_grid_height} (y-length)")
    
    # airfoil dimensions after rotation
    rotated_x_span = x_max - x_min
    rotated_y_span = y_max - y_min
    
    # scaled dimensions in pixels
    chord_pixels_actual = original_chord_length * scale  # this should always be = scaled_chord_pixels
    rotated_x_pixels = rotated_x_span * scale
    rotated_y_pixels = rotated_y_span * scale
    
    print(f"  Original chord length: {original_chord_length:.3f} (normalized)")
    print(f"  Chord in pixels: {chord_pixels_actual:.1f} pixels (constant)")
    print(f"  Airfoil x-span: {(rotated_x_pixels / actual_grid_width) * 100:.1f}% of channel x-length")
    print(f"  Airfoil y-span: {(rotated_y_pixels / scaled_grid_height) * 100:.1f}% of channel y-length")

def convert_all_airfoils(input_folder="airfoil_dat", output_folder="airfoil_pgm",
                        angles=None, include_inverted=False, shorten_domain=False,
                        resolution_scale=1):
    if angles is None:
        angles = [0]  # default to just 0 degrees
    
    input_path = PathLib(input_folder)
    output_path = PathLib(output_folder)
    output_path.mkdir(exist_ok=True)
    
    for dat_file in input_path.glob("*.dat"):
        base_name = dat_file.stem
        
        # generate normal airfoil at different angles
        for angle in angles:
            if angle == 0:
                output_filename = f"{base_name}.pgm"
            else:
                output_filename = f"{base_name}_aoa{angle:+d}.pgm"
            
            output_file = output_path / output_filename
            create_airfoil_pgm(str(dat_file), str(output_file), 
                             angle_deg=angle, shorten_domain=shorten_domain,
                             resolution_scale=resolution_scale)
        
        # generate inverted airfoil at different angles if requested
        if include_inverted:
            for angle in angles:
                if angle == 0:
                    output_filename = f"{base_name}_inverted.pgm"
                else:
                    output_filename = f"{base_name}_inverted_aoa{angle:+d}.pgm"
                
                output_file = output_path / output_filename
                create_airfoil_pgm(str(dat_file), str(output_file), 
                                 angle_deg=angle, inverted=True, shorten_domain=shorten_domain,
                                 resolution_scale=resolution_scale)

if __name__ == "__main__":
    # generate airfoils at multiple angles with inverted versions
    convert_all_airfoils(
        angles=[-60, -30, -25, -20, -15, -10, -5, 0, 5, 10, 15, 20, 25, 30, 60],  # range of angles
        include_inverted=True,            # include inverted for racecar
        shorten_domain=True,            # set to True for shorter domain
        resolution_scale=2               # set to 2, 3, 4, etc. for higher resolution
    )