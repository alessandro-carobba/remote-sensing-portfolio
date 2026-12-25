# Flood damage in Porto Alegre, May 2024

Final project for *Satellite Remote Sensing Applications and Practices*, NTUT.
Alessandro Carobba, 115012050.

The project maps the flood of 11 May 2024 around Porto Alegre (Rio Grande do Sul, Brazil)
with Sentinel-1 backscatter in Google Earth Engine, and uses InSAR coherence to look at
the flooded city, where backscatter sees nothing.

## Files

| File | What it holds |
|---|---|
| `flood_portoalegre.js` | Earth Engine script: filters, speckle filter, dB, difference images, Otsu cuts, masks, areas, exports |
| `city_and_water.py` | Python script: total open water on 11 May and coherence of the built-up ground |
| `hyp3_job.json` | Parameters of the ASF HyP3 InSAR job |

## Data

Study window: 51.80° W to 50.90° W, 30.25° S to 29.72° S.
All Sentinel-1 images are IW mode, VV + VH, descending pass, relative orbit 24.

| Use | Date | Source |
|---|---|---|
| Backscatter, before | 25 Nov 2023 | `COPERNICUS/S1_GRD_FLOAT` |
| Backscatter, after | 11 May 2024 | `COPERNICUS/S1_GRD_FLOAT` |
| InSAR, first date | 11 May 2024 | `S1A_IW_SLC__1SDV_20240511T084941_20240511T085009_053821_068A6E_8BCE` |
| InSAR, second date | 4 Jun 2024 | `S1A_IW_SLC__1SDV_20240604T084924_20240604T084954_054171_069681_839F` |
| Permanent water | | `JRC/GSW1_4/GlobalSurfaceWater` |

InSAR results imported in Earth Engine:

- `projects/project-6fa83398-c3da-44bf-81a/assets/insar_coherence_aoi`
- `projects/project-6fa83398-c3da-44bf-81a/assets/insar_wrapped_phase_aoi`
- `projects/project-6fa83398-c3da-44bf-81a/assets/insar_los_disp_aoi`

## Steps

1. Submit the job in `hyp3_job.json` to [ASF HyP3](https://hyp3-docs.asf.alaska.edu/) and download the product. A free NASA Earthdata account is needed.
2. Clip the coherence, wrapped phase and displacement to the study window and upload them to Earth Engine as image assets, or use the three assets above.
3. Paste `flood_portoalegre.js` in the [Earth Engine Code Editor](https://code.earthengine.google.com/) and press Run. The Console prints the cuts, the areas and the coherence values.
4. Run the Python script on the unzipped HyP3 folder:

```
pip install numpy opencv-python tifffile
python city_and_water.py <HyP3 folder>
```

## Results

| Quantity | Value |
|---|---|
| New open water since 25 Nov 2023, VV | 230.6 km² |
| New open water since 25 Nov 2023, VH | 152.3 km² |
| All open water on 11 May 2024 | 387 km² |
| Low built-up ground that lost its coherence | 29 km² |

The large raw files are not in this repository.
