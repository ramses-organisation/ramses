# Helper sourced by before-test.sh scripts to get a large input file stored
# with Git LFS.
#
# Usage: get_lfs_file <file> <fallback_url>
#
# On success, prints the path of a usable copy of <file> (the LFS file itself,
# or a downloaded copy) on stdout and returns 0. Messages go to stderr.
#
#  Check is  <file> is already the real content (git-lfs installed and the file is downloaded),
#  otherwise download it from  <fallback_url> with wget into <file>.download, leaving the
#      tracked pointer file untouched

is_lfs_pointer() {
    # An LFS pointer is a tiny text file starting with this line
    [ -f "$1" ] && head -c 100 "$1" | grep -q "^version https://git-lfs.github.com/spec/"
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
        mv "${dl}.part" "${dl}"
        echo "${file} downloaded." >&2
    fi
    echo "${dl}"
}
