# Helper sourced by before-test.sh scripts to get a large input file stored
# with Git LFS in tests/data.
#
# Usage: get_lfs_file <file> <fallback_url>
#
# On success, prints the path of a usable copy of <file> (the LFS file itself,
# or a downloaded copy) on stdout and returns 0. Messages go to stderr.
#
# Check if <file> is already the real content (git-lfs installed and the file
# is downloaded), otherwise download it from <fallback_url> with wget into
# <file>.download, leaving the tracked pointer file untouched. The download is
# checked against the sha256 recorded in the pointer file.

is_lfs_pointer() {
    # An LFS pointer is a tiny text file starting with this line
    [ -f "$1" ] && head -c 100 "$1" | grep -q "^version https://git-lfs.github.com/spec/"
}

sha256_of() {
    if command -v sha256sum > /dev/null 2>&1; then
        sha256sum "$1" | cut -d' ' -f1
    elif command -v shasum > /dev/null 2>&1; then
        shasum -a 256 "$1" | cut -d' ' -f1
    fi
}

get_lfs_file() {
    local file="$1"
    local url="$2"

    # If the file is there, all good
    if [ -f "${file}" ] && ! is_lfs_pointer "${file}"; then
        echo "${file} found." >&2
        echo "${file}"
        return 0
    fi

    # Otherwise download it
    local dl="${file}.download"
    if [ ! -f "${dl}" ]; then
        echo "Downloading ${url}..." >&2
        if ! wget --timeout=10 --tries=3 --no-check-certificate -O "${dl}.part" "${url}" >&2; then
            rm -f "${dl}.part"
            echo "Error: could not download ${url}" >&2
            return 1
        fi

        # Check the download against the sha256 in the LFS pointer
        local expected=""
        if is_lfs_pointer "${file}"; then
            expected=$(sed -n 's/^oid sha256:\([0-9a-f]*\)$/\1/p' "${file}")
        fi
        local actual
        actual=$(sha256_of "${dl}.part")
        if [ -z "${expected}" ]; then
            echo "Warning: no sha256 found in ${file}, download not checked." >&2
        elif [ -z "${actual}" ]; then
            echo "Warning: sha256sum and shasum not found, download not checked." >&2
        elif [ "${actual}" != "${expected}" ]; then
            rm -f "${dl}.part"
            echo "Error: sha256 of ${url} does not match ${file}" >&2
            echo "  expected ${expected}" >&2
            echo "  got      ${actual}" >&2
            return 1
        else
            echo "sha256 checked." >&2
        fi

        mv "${dl}.part" "${dl}"
        echo "${file} downloaded." >&2
    fi
    echo "${dl}"
}
