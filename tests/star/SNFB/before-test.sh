if [ ! -d "cosmo_128" ]; then
    echo "cosmo_128 directory does not exist"
    if [ ! -f "cosmo_128.zip" ]; then
        echo "Downloading cosmo_128.zip"
        wget --timeout=10 --tries=3 --content-disposition https://ramses.cnrs.fr/wp-content/uploads/2025/01/cosmo_128.zip  --no-check-certificate
        echo "cosmo_128.zip ICs downloaded."
    fi
    unzip cosmo_128.zip
    echo "cosmo_128 directory extracted"
else
    echo "cosmo_128 directory already exists."
fi
