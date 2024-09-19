##!/bin/bash

# Set the directory for Kraken2 installation and database
KRAKEN2_DIR="/home/mmacowan/mf33/Databases/shotgun/kraken2"
KRAKEN2_DB="/home/mmacowan/mf33/Databases/shotgun/kraken2_database"
KRAKEN2_BUILD="$KRAKEN2_DIR/scripts/kraken2-build"  # Correct path to kraken2-build in the scripts folder
K2MASK_BIN="$KRAKEN2_DIR/src/k2mask"  # Path to k2mask binary

# Step 1: Install Kraken2
echo "Cloning the Kraken2 repository into $KRAKEN2_DIR..."
git clone https://github.com/DerrickWood/kraken2 "$KRAKEN2_DIR"
cd "$KRAKEN2_DIR"
echo "Installing Kraken2..."
bash install_kraken2.sh

# Step 2: Ensure k2mask is available
echo "Building k2mask utility..."
cd "$KRAKEN2_DIR/src"
make k2mask

# Verify if k2mask was built successfully
if [ ! -f "$K2MASK_BIN" ]; then
    echo "Error: k2mask not found. Please ensure the build process was successful."
    exit 1
fi

# Step 3: Add k2mask to PATH
echo "Adding k2mask to PATH..."
export PATH="$KRAKEN2_DIR/src:$PATH"

# Verify if k2mask is available on the PATH
if ! command -v k2mask &> /dev/null; then
    echo "Error: k2mask is not on the PATH."
    exit 1
fi

# Step 4: Verify the installation and correct path to kraken2-build
if [ ! -f "$KRAKEN2_BUILD" ]; then
    echo "Error: kraken2-build not found at $KRAKEN2_BUILD."
    echo "Please check the installation path and ensure Kraken2 is installed correctly."
    exit 1
fi

# Step 5: Create a new database and download the taxonomy
echo "Creating Kraken2 database at $KRAKEN2_DB and downloading taxonomy..."
"$KRAKEN2_BUILD" --download-taxonomy --db "$KRAKEN2_DB"

# Step 6: Load the BLAST module (necessary for low-complexity sequence masking)
echo "Loading BLAST module..."
module load blast

# Step 7: Download standard reference libraries
echo "Downloading reference libraries: archaea, bacteria, fungi, viral..."
"$KRAKEN2_BUILD" --download-library archaea --db "$KRAKEN2_DB"
"$KRAKEN2_BUILD" --download-library bacteria --db "$KRAKEN2_DB"
"$KRAKEN2_BUILD" --download-library fungi --db "$KRAKEN2_DB"
"$KRAKEN2_BUILD" --download-library viral --db "$KRAKEN2_DB"

# Step 8: Download the human genome for host read removal
echo "Downloading the human genome reference..."
"$KRAKEN2_BUILD" --download-library human --db "$KRAKEN2_DB"

# Step 9: Download mouse and rat genomes for future taxonomy assignment
echo "Downloading mouse genome reference..."
"$KRAKEN2_BUILD" --download-library mouse --db "$KRAKEN2_DB"

echo "Downloading rat genome reference..."
"$KRAKEN2_BUILD" --download-library rat --db "$KRAKEN2_DB"

# Step 10: Build the Kraken2 database
echo "Building the Kraken2 database. This may take some time..."
"$KRAKEN2_BUILD" --build --db "$KRAKEN2_DB"

# Step 11: Clean up intermediate files (optional but recommended)
echo "Cleaning up intermediate files..."
"$KRAKEN2_BUILD" --clean --db "$KRAKEN2_DB"

echo "Kraken2 database build completed successfully."
