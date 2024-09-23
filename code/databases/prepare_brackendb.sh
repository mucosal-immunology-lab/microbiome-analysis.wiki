#!/bin/bash

# Set the directories for Bracken installation and database
BRACKEN_DIR="/home/mmacowan/mf33/Databases/shotgun/bracken"
BRACKEN_DB="/home/mmacowan/mf33/Databases/shotgun/bracken_database"
KRAKEN2_DIR="/home/mmacowan/mf33/Databases/shotgun/kraken2"

# Install braken
echo "Cloning the Bracken git directory..."
git clone https://github.com/jenniferlu717/Bracken "$BRACKEN_DIR"
cd "$BRACKEN_DIR"

echo "Running the installation script..."
bash install_bracken.sh

# Add bracken directory to PATH
echo "Adding bracken directory to PATH..."
export PATH="$BRACKEN_DIR:$PATH"

# Build the database
echo "Building the Bracken database..."
bracken-build -d "$BRACKEN_DB" -t 2 -x "$KRAKEN2_DIR"
echo "Bracken preparation complete."