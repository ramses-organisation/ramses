. ../../get_lfs_file.sh

if [ ! -d "cosmo_128" ]; then
    echo "cosmo_128 directory does not exist"
    # The archive is stored with Git LFS in the star/SNFB test
    ARCHIVE=$(get_lfs_file ../../star/SNFB/cosmo_128.zip https://ramses.cnrs.fr/wp-content/uploads/2025/01/cosmo_128.zip) || exit 1
    unzip "${ARCHIVE}"
    echo "cosmo_128 directory extracted"
else
    echo "cosmo_128 directory already exists."
fi
