from spatialdata import bounding_box_query
from matplotlib.colors import LinearSegmentedColormap
from spatialdata.models import get_channel_names
import numpy as np
import matplotlib.colors as mpc
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.patches import Polygon


# def add_cluster_label(cluster_id, cropped_sdata):
# 	table = cropped_sdata["table"].obs
# 	cell_group = table.set_index("cell_id")["Cluster"]   # index = cell_id
# 	shapes = cropped_sdata.shapes["cell_boundaries"]
# 	cluster_cells = cell_group[cell_group == cluster_id].index
# 	subset = shapes.loc[shapes.index.intersection(cluster_cells)]
# 	print(f"Subset size: {subset.shape}")
# 	cropped_sdata.shapes[cluster_id] = subset
# 	#print(sdata)
# 	return(cropped_sdata)

def crop0(x, min_x, min_y, max_x, max_y):
    return bounding_box_query(
        x,
        min_coordinate=[min_x, min_y],
        max_coordinate=[max_x, max_y],
        axes=("x", "y"),
        target_coordinate_system="global",
    )

def define_channel_names(cropped_sdata):
	channel_names = get_channel_names(cropped_sdata["morphology_focus"])
	print(channel_names)
	return(channel_names)

def define_color_scales():
    color_scales = [
        LinearSegmentedColormap.from_list("black_to_blue", ["black", "blue"]),
        LinearSegmentedColormap.from_list("black_to_pink", ["black", "#DF30A1"]),
        LinearSegmentedColormap.from_list("black_to_yellow", ["black", "yellow"]),
        LinearSegmentedColormap.from_list("black_to_lime", ["black", "lime"]),
    ]
    return color_scales

def compute_color_norms(channel_names, cropped_sdata):
	pl_obj = None
	norms = []
	for i,channel in enumerate(channel_names):
	    img0 = cropped_sdata.images["morphology_focus"]["scale0/image"].sel(c=channel)
	    img_np = img0.data.compute()
	    low, high = np.percentile(img_np, [1, 99])
	    norm = mpc.Normalize(vmin=low, vmax=high, clip=True)
	    norms.append(norm)
	print(norms)
	return(norms)

def get_render_data(cropped_sdata):
	color_scales = define_color_scales()
	channel_names = define_channel_names(cropped_sdata)
	norms = compute_color_norms(channel_names, cropped_sdata)
	return(color_scales, channel_names, norms)



def generate_stains_grid_img(cropped_sdata, cluster_id, color_scales, channel_names, norms, save_dir="run"):
	print(f"generating stain grid for {cluster_id}")
	fig, axes = plt.subplots(2, 2, figsize=(12, 12))
	axes = axes.flatten()
	for i,channel in enumerate(channel_names):
	    print(f"Generating {channel} channel")
	    img0 = cropped_sdata.images["morphology_focus"]["scale0/image"].sel(c=channel)
	    img_np = img0.data.compute()
	    low, high = np.percentile(img_np, [1, 99])
	    norm = mpc.Normalize(vmin=low, vmax=high, clip=True)
	    cropped_sdata.pl.render_images("morphology_focus", channel=channel_names[i], cmap=color_scales[i], norm=norm).pl.render_shapes(
	        element=cluster_id,
	        fill_alpha=0,
	        outline_color= "white",
	        outline_alpha=1
	    ).pl.show(
	        ax=axes[i],
	        title=f"{channel} Stain",
	        coordinate_systems="global",
	        colorbar=False
	    )
	    axes[i].axis("off")

	plt.tight_layout(pad=0)
	plt.savefig(f"{save_dir}/{cluster_id}_stains_grid_img.png", transparent=True, bbox_inches="tight", pad_inches=0, dpi=300)
	plt.close(fig)
	print("Saved: stains_grid_img.png")



def generate_composite_img(cropped_sdata, cluster_id, xmin_microns, ymin_microns, save_dir="run"):
	print(f"generating stain grid for {cluster_id}")
	scale = 1 / 0.2125             # microns → pixels
	min_x_um = xmin_microns #15                  # microns
	min_y_um = ymin_microns #2264                # microns

	# print("=== TRANSFORM INFO ===")
	# print("Scale factor (micron→pixel):", scale)
	# print("Min X (um):", min_x_um, " Min Y (um):", min_y_um)

	img0 = cropped_sdata.images["morphology_focus"]["scale0/image"]
	channels = img0.c.values
	H, W = img0.shape[1], img0.shape[2]

	composite = np.zeros((H, W, 3), float)
	from matplotlib.colors import to_rgb

	rgb_map = {
	    channels[0]: np.array(to_rgb("#0000F5")),  # Blue: DAPI 
	    channels[1]: np.array(to_rgb("#BA3A8E")),  # Pink: ATP1A1/CD45/E-Cadherin 
	    channels[2]: np.array(to_rgb("#FBFB53")),  # Yellow: 18S
	    channels[3]: np.array(to_rgb("#75FC4C")),  # Green: AlphaSMA/Vimentin
	}
	# Blue: DAPI 
	#Pink: ATP1A1/CD45/E-Cadherin 
	#Yellow: 18S
	#Green: AlphaSMA/Vimentin
	# print("RGB map:", rgb_map)

	# print("\n=== Build composite ===")

	for ch in channels:
	    arr = img0.sel(c=ch).data.compute().astype(float)
	    low, high = np.percentile(arr, [1, 99])
	    arr_norm = np.clip((arr - low) / (high - low), 0, 1)
	    GAMMA = 1.4  # larger = darker
	    arr_norm = arr_norm ** GAMMA
	    color_vec = rgb_map[ch]    # shape (3,)
	    # blend normalized intensity into RGB
	    composite += arr_norm[..., None] * color_vec
	    #print(f"Channel {ch} normalized and added to RGB[{rgb_map[ch]}]")

	composite = np.clip(composite, 0, 1)

	# Extract all shapes belonging to this cell ID
	shapes_df = cropped_sdata.shapes[cluster_id]

	# print(f"Found {len(shapes_df)} polygon(s) for cell {cluster_id}")

	coords_px_list = []

	for i in range(len(shapes_df)): 
	    shape = shapes_df.iloc[i].geometry
	    # exterior polygon coordinates in microns
	    coords_um = np.array(shape.exterior.coords)
	    #print(f"\n=== Polygon {i+1}: Micron coords ===")
	    #print(coords_um[:5])
	    #print("micron x-range:", coords_um[:,0].min(), coords_um[:,0].max())
	    #print("micron y-range:", coords_um[:,1].min(), coords_um[:,1].max())
	    # convert to pixel coordinates
	    coords_px = np.zeros_like(coords_um)
	    coords_px[:,0] = (coords_um[:,0] - min_x_um) * scale
	    coords_px[:,1] = (coords_um[:,1] - min_y_um) * scale

	    # print("\n=== Polygon in pixel coords ===")
	    # print(coords_px[:5])
	    # print("pixel x-range:", coords_px[:,0].min(), coords_px[:,0].max())
	    # print("pixel y-range:", coords_px[:,1].min(), coords_px[:,1].max())

	    # if (coords_px[:,0].min() < 0 or coords_px[:,1].min() < 0 or
	    #     coords_px[:,0].max() > W or coords_px[:,1].max() > H):
	    #     print("WARNING: Polygon is partially outside the pixel bounds.")
	    # else:
	    #     print("Polygon fits inside the pixel image.")

	    coords_px_list.append(coords_px)

	fig, ax = plt.subplots(figsize=(10, 10))
	ax.imshow(composite, origin="upper")

	for coords_px in coords_px_list:
	    ax.add_patch(
	        Polygon(coords_px, closed=True, fill=False,
	                edgecolor="white", linewidth=2.5)
	    )

	ax.set_axis_off()
	fig.tight_layout(pad=0)
	fig.savefig(f"{save_dir}/{cluster_id}_overlay_final.png", transparent=True, bbox_inches="tight", pad_inches=0, dpi=300)
	print("Saved overlay_final.png")















