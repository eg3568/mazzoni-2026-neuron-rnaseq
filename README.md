# day15Neurons
Scripts used for analyzing images and RNAseq data

===============================================================================
NEURONAL QUANTIFICATION PIPELINE - USER GUIDE
===============================================================================

WHAT IT DOES
------------
Takes microscope images (.nd2 or .tif), finds every neuronal cell body and
every nucleus, and reports two things:

  1. Differentiation efficiency = % of nuclei that belong to a neuron
     (neuron-marker-positive somata / DAPI-positive nuclei)
  2. Marker-positive fraction  = % of those neurons positive for a
     subtype marker (HB9, PHOX2B, TrkA, GAD65/67, vGLUT1)

Software: Cellpose 3.1.1.2, Python 3.10, Apple M2 GPU (MPS).


EVERY TIME YOU OPEN A NEW TERMINAL, RUN THESE TWO LINES FIRST
-------------------------------------------------------------
    cd ~/Desktop/neuron_quant
    conda activate neuron_quant

The prompt must then start with (neuron_quant). If it does not, nothing works.


=== STEP A: PUT THE IMAGES IN =================================================

Copy or drag your image files into:

    ~/Desktop/neuron_quant/images/

Subfolders are fine - the script searches inside them.
Any folder named "Discard" is ignored automatically.


=== STEP B: MAKE THE SAMPLE SHEET =============================================

    python 1_make_sheet.py

This creates samples.csv, one row per image. Open it in Excel:

    open -a "Microsoft Excel" samples.csv

COLUMNS THE SCRIPT FILLS IN FOR YOU (do not edit):
    relpath        file location - this is the ID, leave alone
    filename       file name
    n_channels     how many channels the file has
    channel_names  the fluorophore names, in order, e.g. DAPI | CY5 | GFP
    um_per_px      pixel size read from the file
    CHECK          warnings about rows that need your attention

COLUMNS YOU MUST CHECK OR FILL IN:
    use                yes = analyse this image, no = skip it
    dapi_channel       index of the DAPI channel      (0, 1, 2, ...)
    neuron_channel     index of MAP2 or TUBB3         (0, 1, 2, ...)
    marker_channel     index of the subtype marker    (0, 1, 2, ...)
    subtype            iN, iIN, iBFCN, iOMN, iSMN
    marker_name        vGLUT1, GAD65_67, TrkA, PHOX2B, HB9, or NONE
    replicate          rep1, rep2, rep3 ... one per independent differentiation
    is_negative_control  yes only for primary-antibody-omitted images
    pan_marker         MAP2 or TUBB3
    notes              anything you want to record

IMPORTANT - CHANNEL INDICES START AT 0:
    channel_names = "DAPI 25% | CY5 | GFP"
                       index 0   index 1  index 2
    So if MAP2 is on CY5 and the marker is on GFP, you type:
        dapi_channel = 0,  neuron_channel = 1,  marker_channel = 2

    The channel ORDER IS NOT THE SAME IN EVERY FOLDER. Always read the
    channel_names column for that row rather than assuming.

IMPORTANT - REPLICATE vs FIELD:
    Several images from the SAME dish get the SAME replicate name.
    A repeat of the whole differentiation gets a DIFFERENT replicate name.
    This is what determines the n reported in the paper, so get it right.

MARKER_NAME = NONE:
    Use this when there is no subtype marker in the image (MAP2-only
    staining). Those images count toward differentiation efficiency only.

SAVE AS CSV, keeping the filename samples.csv.


=== STEP C: TEST ON A FEW IMAGES ==============================================

    python 2_analyze.py --limit 6

Then LOOK AT THE OVERLAYS. This is the most important step:

    open results/overlays_neuron

Cyan outlines should sit on the neuronal cell bodies. Fix problems like this:

    somata missed .................. add  --cellprob -2.0
    background debris outlined ..... add  --cellprob 0.0
    one soma split into pieces ..... add  --soma_um 20
    several somata merged .......... add  --soma_um 12

Example:
    python 2_analyze.py --limit 6 --soma_um 20 --cellprob -2.0

Also check that the printed channel names are right. Each line shows:
    dapi=0'DAPI 25%' neuron=1'CY5' marker=2'GFP'
If a role points at the wrong fluorophore, fix the index in samples.csv.

Do not go further until the overlays look correct. The neuron count is the
denominator of every percentage, so an error here spreads everywhere.


=== STEP D: RUN EVERYTHING ====================================================

    python 2_analyze.py --soma_um 15 --cellprob -1.0

(use whatever settings worked in Step C)

Outputs in the results/ folder:
    RESULTS.xlsx          spreadsheet: per_field, per_soma, snr_distribution
    per_field.csv         one row per image, with efficiency
    per_soma.csv          one row per cell - the key file
    skipped.csv           any images that could not be processed, and why
    overlays_neuron/      QC pictures, soma outlines on MAP2/TUBB3
    overlays_marker/      the same outlines on the marker channel
    masks/               the segmentation masks
    run_parameters.json   every setting used, for the methods section

At the end it prints the snr distribution. snr = how many times brighter a
cell is than the background of its own field. This is what you threshold on,
and it is robust to images taken with different laser settings.


=== STEP E: CHOOSE THRESHOLDS =================================================

    python 3_score.py --sweep

This prints the % of cells that would be called positive at each threshold,
plus the snr distribution of your negative controls.

Choose a threshold per marker. Two defensible ways:
  (a) just above the 99th percentile of the negative controls, or
  (b) the value matching a blinded manual count done in Fiji
      (Plugins > Analyze > Cell Counter)

DO NOT pick a threshold just because it reproduces a number already written
in the manuscript. Choose it from the controls or from manual counts, then
report whatever comes out.

Create the threshold file:
    python 3_score.py          (first run creates thresholds.csv)
    open -a "Microsoft Excel" thresholds.csv
Edit the numbers, save as CSV.


=== STEP F: FINAL RESULTS =====================================================

    python 3_score.py

Outputs:
    FINAL_RESULTS.xlsx          <-- the numbers for the figures
    SUMMARY_marker.csv          marker-positive % per subtype
    SUMMARY_efficiency.csv      differentiation efficiency % per subtype
    per_replicate_marker.csv    one row per replicate, for plotting and stats
    per_field_marker.csv        one row per image

You can re-run step F with different thresholds as often as you like - it is
instant and does not re-segment anything.


=== TROUBLESHOOTING ===========================================================

"command not found" or "No module named ..."
    You forgot:  conda activate neuron_quant

"No .nd2 or .tif files found"
    Images are not in ~/Desktop/neuron_quant/images/

Terminal shows ">" and seems stuck
    A paste was cut off. Press Ctrl+C and paste the whole block again.

Everything lands in skipped.csv
    Open results/skipped.csv - the reason column says exactly what is wrong.
    Usually a channel index is blank or out of range in samples.csv.

It runs very slowly
    If the images are in Dropbox, right-click the folder in Finder and choose
    "Make available offline" first, or copy them to the Desktop.


=== WHAT TO KEEP FOR THE PAPER ================================================

Deposit these alongside the manuscript:
    1_make_sheet.py, 2_analyze.py, 3_score.py
    samples.csv          (which image was which)
    thresholds.csv       (the thresholds used)
    run_parameters.json  (software versions and all settings)
    results/per_soma.csv (lets anyone re-threshold independently)
    environment.yml + pip_freeze_actual.txt (the software environment)

For the methods section you need: Cellpose version (3.1.1.2), the models
(cyto2 for somata, nuclei for DAPI), soma and nuclear diameter in microns,
cellprob and flow thresholds, the snr threshold per marker, and how the
threshold was chosen.
===============================================================================
