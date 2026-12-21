. ../../data/get_lfs_file.sh

if [ ! -d "dwarf_galaxy" ]; then
    echo "dwarf_galaxy ICs directory does not exist"
    ARCHIVE=$(get_lfs_file ../../data/dwarf_galaxy.tar https://ramses.cnrs.fr/wp-content/uploads/2026/02/dwarf_galaxy.tar) || exit 1
    tar -xvf "${ARCHIVE}"
    echo "dwarf_galaxy ICs extracted"
else
    echo "dwarf_galaxy ICs  directory already exists."
fi
