. ../../get_lfs_file.sh

if [ -d "cosmo_64" ]; then
    echo "cosmo_64 directory already exists."
else
    # Reuse the 128^3 ICs from cosmo test if present
    ICDIR="../cosmo/cosmo_128"
    if [ ! -d "${ICDIR}" ]; then
        echo "cosmo_128 directory does not exist"
        # The archive is stored with Git LFS in the star/SNFB test
        ARCHIVE=$(get_lfs_file ../../star/SNFB/cosmo_128.zip https://ramses.cnrs.fr/wp-content/uploads/2025/01/cosmo_128.zip) || exit 1
        unzip "${ARCHIVE}"
        ICDIR="cosmo_128"
        echo "cosmo_128 directory extracted"
    fi

    # Degrade to level 6
    echo "Degrading ${ICDIR} to cosmo_64..."
    ${FC:-gfortran} -O2 -o degrade_grafic ../../../utils/f90/degrade_grafic.f90
    mkdir -p cosmo_64
    ./degrade_grafic ${ICDIR} cosmo_64
    rm -f degrade_grafic
fi
