#!/bin/bash
#SBATCH --time=4:00:00
#SBATCH --mem=160GB
#SBATCH --cpus-per-task=24
#SBATCH --ntasks=1
#SBATCH --partition=genomics
#SBATCH --qos=genomics

# Load the newer git module
module load git/2.38.1

# Set the directories for Bracken installation and database
BRACKEN_DIR="/home/mmacowan/mf33/Databases/shotgun/bracken"
KRAKEN2_DIR="/home/mmacowan/mf33/Databases/shotgun/kraken2"
KRAKEN2_DB="/home/mmacowan/mf33/Databases/shotgun/kraken2_database"

# Install braken
echo "Cloning the Bracken git directory..."
git clone https://github.com/jenniferlu717/Bracken "$BRACKEN_DIR"
cd "$BRACKEN_DIR"

echo "Running the installation script..."
bash install_bracken.sh

# Add bracken directory to PATH
echo "Adding bracken directory to PATH..."
export PATH="$BRACKEN_DIR:$PATH"

# Add kraken2 to PATH
echo "Adding kraken2 to PATH..."
export PATH="$KRAKEN2_DIR:$KRAKEN2_DIR/src:$KRAKEN2_DIR/scripts:$PATH"

# Create symbolic link for the classify function
echo "Creating symbolic link for kraken2 classify..."
CLASSIFY_ORIGINAL="/home/mmacowan/mf33/Databases/shotgun/kraken2/src/classify"
CLASSIFY_SYMLINK="/home/mmacowan/mf33/Databases/shotgun/kraken2/scripts/classify"
ln -s $CLASSIFY_ORIGINAL $CLASSIFY_SYMLINK

# Build the database
echo "Building the Bracken database..."
bracken-build -d "$KRAKEN2_DB" -t 24
echo "Bracken preparation complete."