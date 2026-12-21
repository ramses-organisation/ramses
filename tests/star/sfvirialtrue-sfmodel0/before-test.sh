if [ ! -d "dwarf_galaxy" ]; then
    echo "dwarf_galaxy ICs directory does not exist"
    if [ ! -f "dwarf_galaxy.tar" ]; then
        echo "Downloading dwarf_galaxy.tar"
        wget --timeout=10 --tries=3 --content-disposition https://ramses.cnrs.fr/wp-content/uploads/2026/02/dwarf_galaxy.tar  --no-check-certificate
        echo "dwarf_galaxy ICs downloaded."
    fi
    tar -xvf dwarf_galaxy.tar
    echo "dwarf_galaxy ICs extracted"
else
    echo "dwarf_galaxy ICs  directory already exists."
fi
