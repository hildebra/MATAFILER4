#!/usr/bin/env bash
# Install and update the environments used by MATAFILER4.

set -Eeuo pipefail
ulimit -c 0 || true

REMOVE_LEGACY_ENVS=0
CLEAN_INSTALL=0
REFRESH_DATABASES=0
WITH_GENOMEFACE=0
INSTALL_MARKER=""

usage() {
	cat <<'EOF'
Usage: installer.sh [options]

Options:
  --clean               Clean installation: remove the obsolete environments (as
                        --remove-legacy-envs), remove all MATAFILER4 environments and create
                        them again, then run micromamba clean --all (which also clears the
                        index cache). Databases are kept. MF4genomeface is removed and created again only
                        with --with-genomeface.
  --with-genomeface     Install or update the optional MF4genomeface environment (GenomeFace,
                        -Binner 4; about 9 GB, runs on a GPU node). Without this option it is
                        not installed, and an existing one is left as it is.
  --remove-legacy-envs  Remove obsolete environments of earlier installers: MG-TK's MGTK*,
                        MATAFILER3's MFF, and MF4binners, MF4motus and MF4_R (merged into MF4
                        and MF4checkm2 in MATAFILER4 4.2.0).
  --refresh-databases   Redownload the CheckM2, MetaPhlAn, mOTUs and sylph databases, and the
                        functional databases (KOfam, AMRFinderPlus, mobileOG-db, CARD, VFDB,
                        TCDB, CAZy).
  -h, --help            Show this help message.
EOF
}

die() {
	echo "ERROR: $*" >&2
	exit 1
}

retry_command() {
	local description=$1
	local max_attempts=$2
	local delay_seconds=$3
	shift 3

	local attempt status
	for ((attempt = 1; attempt <= max_attempts; attempt++)); do
		if "$@"; then
			return 0
		else
			status=$?
		fi

		if ((attempt == max_attempts)); then
			echo "$description failed after $max_attempts attempts." >&2
			return "$status"
		fi

		echo "$description failed (attempt $attempt/$max_attempts); retrying in $delay_seconds seconds." >&2
		sleep "$delay_seconds"
	done
}

# Whether files can be created in a directory, tried with a probe file. "[[ -w ]]" can be wrong on
# HPC file systems: when the real and effective group differ (newgrp, some batch or login setups),
# glibc decides from the mode bits alone and ignores the ACLs that often grant project write access.
directory_writable() {
	local probe="$1/.mf4-write-test.$$.$RANDOM"
	if { : > "$probe"; } 2>/dev/null; then
		rm -f -- "$probe"
		return 0
	fi
	return 1
}

ensure_writable_directory() {
	local directory=$1

	mkdir -p -- "$directory" || return 1
	if directory_writable "$directory"; then
		return 0
	fi

	# Repair missing owner write/search bits, but never change a directory owned by
	# another account or attempt to override an HPC ACL.
	if [[ -O "$directory" ]] && chmod u+rwx -- "$directory" && directory_writable "$directory"; then
		echo "Enabled owner write access for $directory"
		return 0
	fi

	return 1
}

while (($#)); do
	case "$1" in
		--remove-legacy-envs) REMOVE_LEGACY_ENVS=1 ;;
		--clean) CLEAN_INSTALL=1; REMOVE_LEGACY_ENVS=1 ;;
		--refresh-databases) REFRESH_DATABASES=1 ;;
		--with-genomeface) WITH_GENOMEFACE=1 ;;
		-h|--help) usage; exit 0 ;;
		*) usage >&2; die "Unknown option: $1" ;;
	esac
	shift
done

if [[ -n "${MAMBA_EXE:-}" ]]; then
	if [[ -x "$MAMBA_EXE" ]]; then
		MAMBA_E="$MAMBA_EXE"
	else
		MAMBA_E="$(command -v -- "$MAMBA_EXE" || true)"
	fi
else
	MAMBA_E="$(command -v micromamba || true)"
fi

[[ -n "$MAMBA_E" ]] || die "micromamba could not be found. Set MAMBA_EXE or add micromamba to PATH."
command -v git >/dev/null 2>&1 || die "git could not be found in PATH."

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" >/dev/null 2>&1 && pwd)"
MFdir="$(realpath -s -- "$SCRIPT_DIR/../..")"
INSTdir="$MFdir/helpers/install"
INSTALL_MARKER="$INSTdir/runningInstall.sto"

# shellcheck disable=SC2329  # Invoked by the EXIT trap.
cleanup() {
	local status=$?
	if [[ -n "$INSTALL_MARKER" && -e "$INSTALL_MARKER" ]]; then
		if ((status == 0)); then
			rm -f -- "$INSTALL_MARKER"
		else
			echo "Installation failed; leaving $INSTALL_MARKER in place." >&2
		fi
	fi
}

# shellcheck disable=SC2329  # Invoked by the ERR trap.
report_error() {
	local status=$?
	echo "Installer command failed at line $1 with status $status." >&2
	return "$status"
}

trap cleanup EXIT
trap 'report_error "$LINENO"' ERR

env_list() {
	"$MAMBA_E" env list
}

# env_exists NAME [LISTING]: LISTING is env_list output, to check several names against one listing
env_exists() {
	local target=$1
	local environment_list=${2-}
	if [[ -z "$environment_list" ]]; then
		environment_list="$(env_list)" || die "Unable to list micromamba environments."
	fi
	awk -v target="$target" 'NR > 1 && $1 == target { found=1 } END { exit !found }' <<<"$environment_list"
}

find_in_bashrc() {
	local marker=$1
	[[ -f "$HOME/.bashrc" ]] && grep -Fq -- "$marker" "$HOME/.bashrc"
}

# After each environment: micromamba keeps every downloaded tarball next to its unpacked package, and
# packages that updates replaced stay in the cache. Both can fill a small home directory before the
# last environment is built. The index cache is kept, so the next solve needs no new repodata download.
trim_package_cache() {
	"$MAMBA_E" clean --packages --tarballs --trash --yes >/dev/null 2>&1 \
		|| echo "WARNING: micromamba clean failed; the package cache was not trimmed." >&2
}

# An existing environment is updated in place (micromamba install -f), also when its definition changed:
# removing and recreating it costs a full download and solve. An in-place update never removes packages a
# definition dropped; --clean recreates all environments from scratch.
ensure_environment() {
	local name=$1
	local definition=$2
	local log="$MFdir/.install_${name}.log"
	local action

	[[ -r "$definition" ]] || die "Cannot read $definition."
	if env_exists "$name"; then
		action=install
		echo "Updating $name environment"
	else
		action=create
		echo "Creating $name environment"
	fi

	if "$MAMBA_E" "$action" --name "$name" --channel-priority flexible -y -f "$definition" \
			>"$log" 2>&1; then
		rm -f -- "$log"
		trim_package_cache
	else
		local status=$?
		trim_package_cache
		echo "ERROR: micromamba $action failed for $name (exit $status). Last lines of the log:" >&2
		tail -n 15 -- "$log" >&2
		echo "Full log: $log" >&2
		return "$status"
	fi
}

verify_environment_tools() {
	local environment=$1
	local definition=$2
	local purpose=$3
	shift 3

	local tool
	local -a missing=()
	for tool in "$@"; do
		if ! "$MAMBA_E" run -n "$environment" "$tool" --version >/dev/null 2>&1 \
				&& ! "$MAMBA_E" run -n "$environment" "$tool" --help >/dev/null 2>&1; then
			missing+=("$tool")
		fi
	done

	if ((${#missing[@]})); then
		die "$purpose tools are missing from $environment after its Conda update: ${missing[*]}. Check $definition and rerun the installer."
	fi

	echo "Verified $purpose tools in $environment: $*"
}

# version a definition pins for a package ("- [channel::]name=1.2.3" or "name ==1.2.3"), empty if unpinned
yml_pin() {
	sed -n "s/^[[:space:]]*-[[:space:]]*\([A-Za-z-]*::\)\{0,1\}$2[[:space:]]*==\{0,1\}[[:space:]]*\([0-9][^[:space:]#,]*\).*/\2/p" "$1" | head -n 1
}

# Environments that earlier installers created and nothing uses any more: MG-TK's MGTK*, MATAFILER3's MFF,
# and MF4binners, MF4motus and MF4_R (merged into MF4 and MF4checkm2 in 4.2.0). MF4whokar and
# MF4metaMDBG were only named in old config entries.
LEGACY_ENVS=(MGTK MGTK_R MGTKbinners MGTKcheckm2 MGTKgtdbtk MGTKmetaMDBG MGTKphylo MGTKsemibin MGTKwhokar
	MFF MF4binners MF4motus MF4_R MF4whokar MF4metaMDBG)
# Names old MG-TK installers used that are too generic to remove unasked: only reported.
POSSIBLE_LEGACY_ENVS=(checkm2 motus Rbase comeBin metaMDBG)

# the environments the current definitions create (name: of each helpers/install/*.yml)
defined_environments() {
	sed -n 's/^name:[[:space:]]*\([A-Za-z0-9_.-]*\).*/\1/p' "$INSTdir"/*.yml
}

remove_environment() {
	local name=$1
	local kind=$2
	echo "Removing $kind environment $name"
	"$MAMBA_E" env remove -y -n "$name" >/dev/null || die "Could not remove environment $name."
	if [[ "${CONDA_DEFAULT_ENV:-}" == "$name" ]]; then
		echo "NOTE: $name was active in this shell; deactivate and activate it again once the installer is done."
	fi
}

handle_legacy_environments() {
	local name listing
	listing="$(env_list)" || die "Unable to list micromamba environments."
	for name in "${LEGACY_ENVS[@]}"; do
		if ! env_exists "$name" "$listing"; then
			continue
		fi
		if ((REMOVE_LEGACY_ENVS)); then
			remove_environment "$name" obsolete
		else
			echo "Obsolete environment $name was left untouched; use --clean or --remove-legacy-envs to remove it."
		fi
	done
	for name in "${POSSIBLE_LEGACY_ENVS[@]}"; do
		if env_exists "$name" "$listing"; then
			echo "Environment $name may be left over from MG-TK; it is kept because its name is generic." \
				"If MG-TK created it, remove it with: micromamba env remove -n $name"
		fi
	done
}

# Environments installed only on request: --with-genomeface
OPTIONAL_GPU_ENVS=(MF4genomeface)

is_optional_gpu_environment() {
	local name=$1 optional
	for optional in "${OPTIONAL_GPU_ENVS[@]}"; do
		[[ "$optional" == "$name" ]] && return 0
	done
	return 1
}

# --clean: remove the environments of the current definitions, so they are created from scratch.
# MF4genomeface only with --with-genomeface, which creates it again.
remove_defined_environments() {
	local name listing
	listing="$(env_list)" || die "Unable to list micromamba environments."
	while read -r name; do
		if [[ -z "$name" ]] || ! env_exists "$name" "$listing"; then
			continue
		fi
		if is_optional_gpu_environment "$name" && ((WITH_GENOMEFACE == 0)); then
			echo "Keeping $name: it is removed and created again only with --with-genomeface."
			continue
		fi
		remove_environment "$name" MATAFILER4
	done < <(defined_environments)
}

# --clean, after all environments are built: unused packages (also those of removed environments),
# tarballs, index cache, lock files, and *.mamba_trash files that updates left in environments
clean_package_cache() {
	echo "Removing unused packages and tarballs from micromamba's package cache, and *.mamba_trash files"
	"$MAMBA_E" clean --all --trash --yes >/dev/null \
		|| echo "WARNING: micromamba clean failed; the environments themselves are installed." >&2
}

# GenomeFace (-Binner 4) needs a GPU and about 9 GB (its own package, CUDA 11.7, cuDNN, TensorFlow,
# RAPIDS): installed and updated only with --with-genomeface.
ensure_genomeface_environment() {
	local name=MF4genomeface
	if ((WITH_GENOMEFACE)); then
		ensure_optional_environment "$name" "$INSTdir/MF4genomeface.yml"
	elif env_exists "$name"; then
		echo "Leaving $name as it is: update it with --with-genomeface, or free its ~9 GB with:" \
			"$MAMBA_E env remove -n $name"
	else
		echo "Skipping the optional $name environment (GenomeFace, -Binner 4, ~9 GB, GPU);" \
			"install it with --with-genomeface."
	fi
}

# A failed optional environment does not stop the installer: its packages may be unavailable when the
# installer runs (GenomeFace comes from an external channel).
ensure_optional_environment() {
	local name=$1
	local definition=$2

	if ensure_environment "$name" "$definition"; then
		return 0
	fi

	echo "WARNING: Optional environment $name could not be installed or updated; continuing without it." >&2
	return 0
}

# DBDir (config.txt) holds all databases, about 200 GB, possibly shared by several installations. The
# installer does not run without it: it must be set to the absolute path of an existing directory.
# Sets DB_DIR.
check_database_dir() {
	local config=$1 value
	command -v perl >/dev/null 2>&1 || die "perl could not be found in PATH."
	if ! value="$(perl "$INSTdir/configPath.pl" "$config" DBDir 2>&1)"; then
		die "DBDir is not set correctly in $config: ${value##*$'\n'}
Set DBDir to an existing directory for the databases (about 200 GB; it can be shared with other users' installations) and rerun the installer."
	fi
	DB_DIR="${value%/}"
	if [[ -z "$DB_DIR" ]]; then
		die "DBDir is not set in $config. Set it to an existing directory for the databases (about 200 GB; it can be shared with other users' installations) and rerun the installer."
	fi
	if [[ "$DB_DIR" != /* ]]; then
		die "DBDir in $config is '$DB_DIR', not an absolute path. Set it to an existing directory for the databases and rerun the installer."
	fi
	if [[ ! -d "$DB_DIR" ]]; then
		die "DBDir in $config is $DB_DIR, which does not exist. Set DBDir to an existing directory for the databases (about 200 GB; it can be shared with other users' installations), or create this one (mkdir -p $DB_DIR), and rerun the installer."
	fi
	# DBDir is often a symlink to project storage: where the data really goes is its target
	local real real_mf real_home
	real="$(realpath -- "$DB_DIR" 2>/dev/null || printf '%s' "$DB_DIR")"
	real_mf="$(realpath -- "$MFdir" 2>/dev/null || printf '%s' "$MFdir")"
	real_home="$(realpath -- "${HOME:-/nonexistent}" 2>/dev/null || printf '%s' "${HOME:-/nonexistent}")"
	if [[ "$real" == "$DB_DIR" ]]; then
		echo "Databases are kept in DBDir $DB_DIR"
	else
		echo "Databases are kept in DBDir $DB_DIR (-> $real)"
	fi
	if ! directory_writable "$DB_DIR"; then
		echo "WARNING: DBDir $DB_DIR is not writable for you: databases already there are used, missing ones cannot be downloaded." >&2
	fi
	case "$real/" in
		"${real_mf%/}"/*|"${real_home%/}"/*)
			echo "WARNING: DBDir $DB_DIR is in your home or MATAFILER4 directory. The databases need about 200 GB" \
				"(GTDB-Tk data alone about 110 GB); a project or shared directory is usually better." >&2 ;;
	esac
}

# The databases go where the pipeline looks for them: the config keys hostileDB, checkm2DB, metPhl2_db,
# motus2_DB, GTDBtk_DB, sylph_DB and sylph_taxDB, read from the MATAFILER config (by default under DBDir).
# Never inside an environment. Sets HOSTILE_DB, CM2_DIAMOND_DB and CM2DB (the --download directory),
# METAPHLAN_DB, MP4DB and METAPHLAN_DB_INDEX (--db_dir and --index), MOTUSDB, GTDBTK_DB, SYLPH_DB and
# SYLPH_TAXDB (two files). A key that is not set leaves its variables empty.
read_database_locations() {
	local config=$1 output
	local -a values
	command -v perl >/dev/null 2>&1 || die "perl could not be found in PATH."
	output="$(perl "$INSTdir/configPath.pl" "$config" hostileDB checkm2DB metPhl2_db motus2_DB GTDBtk_DB sylph_DB sylph_taxDB)" \
		|| die "Cannot read the database locations from $config. Check its paths (e.g. DBDir) and rerun the installer."
	mapfile -t values <<<"$output"
	HOSTILE_DB="${values[0]:-}"
	CM2_DIAMOND_DB="${values[1]:-}"
	METAPHLAN_DB="${values[2]:-}"
	MOTUSDB="${values[3]:-}"
	GTDBTK_DB="${values[4]:-}"
	SYLPH_DB="${values[5]:-}"
	SYLPH_TAXDB="${values[6]:-}"
	HOSTILE_DB="${HOSTILE_DB%/}"
	METAPHLAN_DB="${METAPHLAN_DB%/}"
	MOTUSDB="${MOTUSDB%/}" # the directory that holds db_mOTU/
	GTDBTK_DB="${GTDBTK_DB%/}"
	# MATAF4.pl splits metPhl2_db into MetaPhlAn's --db_dir and --index
	MP4DB=""
	METAPHLAN_DB_INDEX=""
	if [[ "$METAPHLAN_DB" == */?* ]]; then
		MP4DB="${METAPHLAN_DB%/*}"
		METAPHLAN_DB_INDEX="${METAPHLAN_DB##*/}"
	fi
	# "checkm2 database --download --path DIR" writes DIR/CheckM2_database/<name>.dmnd
	CM2DB=""
	if [[ "$CM2_DIAMOND_DB" =~ ^(.+)/CheckM2_database/[^/]+$ ]]; then
		CM2DB="${BASH_REMATCH[1]}"
	fi
}

skip_database() {
	echo "WARNING: $2 is not set in config.txt; the $1 database is not installed." >&2
}

# DBDir may be shared by the MATAFILER4 installations of several users (one download for all). So
# databases this installer downloads are made readable for everyone, and a version marker that
# cannot be written (a folder of another user) does not stop the installer.
share_database() {
	# -H: also into a database directory that is itself a symlink
	chmod -RH a+rX -- "$1" 2>/dev/null \
		|| echo "NOTE: could not make all of $1 readable for other users (files of another owner?)."
}

write_marker() {
	{ printf '%s\n' "$2" > "$1"; } 2>/dev/null \
		|| echo "NOTE: could not write $1 (a database folder of another user?); the database is used as it is."
}

# version of a tool in an environment ("checkm2 --version", "gtdbtk --version"), else the fallback
installed_tool_version() {
	local version
	version="$("$MAMBA_E" run -n "$1" "$2" --version 2>/dev/null | grep -oE '[0-9]+\.[0-9]+(\.[0-9]+)?' | head -n 1)" || true
	printf '%s\n' "${version:-$3}"
}

# CheckM2/GTDB-Tk database table: helpers/install/dbVersions.pl
database_folder() {
	perl "$INSTdir/dbVersions.pl" folder "$1" "$2" 2>/dev/null || printf '%s\n' "(unknown for $1 $2)"
}

# true unless the database at $3 is known to be for other versions of tool $1 (version $2)
database_fits() {
	local message status=0
	message="$(perl "$INSTdir/dbVersions.pl" check "$1" "$2" "$3")" || status=$?
	if ((status == 1)); then
		echo "WARNING: $message" >&2
		return 1
	fi
	((status == 0)) && echo "$message"
	return 0
}

# a complete mOTUs database in DIR/db_mOTU: the marker downloadMGDB writes last, or (older downloads)
# its version file
motus_database_present() {
	[[ -e "$1/db_mOTU/db_mOTU.downloaded" ]] || compgen -G "$1/db_mOTU/mOTUsv*.versions" >/dev/null
}

# an earlier, unversioned install of the same database is linked under the versioned name
adopt_database() {
	local message
	if message="$(perl "$INSTdir/dbVersions.pl" adopt "$1" "$2")"; then
		echo "$message"
	fi
	return 0
}

database_current() {
	local marker=$1
	local expected=$2
	((REFRESH_DATABASES == 0)) && [[ -f "$marker" ]] && [[ "$(<"$marker")" == "$expected" ]]
}

# sylph (-profileSylph): the prebuilt GTDB R232 databases and the GTDB R232 taxonomy of their genomes, as
# the sylph documentation lists them (https://sylph-docs.github.io/pre-built-databases/). The authors ask
# for downloads from their own host; https://storage.googleapis.com/sylph-stuff is its mirror. The
# taxonomy file is the one "sylph-tax download" fetches (sylph-tax 1.9.2).
SYLPH_DB_SOURCE="https://faust.compbio.cs.cmu.edu/sylph-stuff"
SYLPH_TAX_SOURCE="https://zenodo.org/records/19646381/files"

# Prints where a sylph file is downloaded from, by its name; nothing for any other file (a database
# of another release or of the user's own genomes, which the installer leaves to the user).
sylph_source_url() {
	local name=${1##*/}
	case "$name" in
		gtdb-r232-c*-dbv*.syl2db|gtdb-r232-c*-dbv*.syldb) printf '%s/%s\n' "$SYLPH_DB_SOURCE" "$name" ;;
		gtdb_r232_metadata.tsv.gz) printf '%s/%s\n' "$SYLPH_TAX_SOURCE" "$name" ;;
	esac
}

# Downloads URL to FILE through FILE.part, which a further attempt resumes (wget -c): the database is
# 20 GB. A complete download alone gets the final name.
download_database_file() {
	local url=$1 file=$2
	"$MAMBA_E" run -n MF4 wget -c -nv -O "$file.part" "$url" && mv -f -- "$file.part" "$file"
}

# The sylph database (sylph_DB) and the taxonomy of its genomes (sylph_taxDB): two files. A file that is
# there is used; one of the names above is downloaded; any other is left to the user.
install_sylph_database() {
	local marker expected file url directory created complete=1
	if [[ -z "$SYLPH_DB" || -z "$SYLPH_TAXDB" ]]; then
		skip_database sylph "sylph_DB or sylph_taxDB"
		return 0
	fi
	marker="${SYLPH_DB%/*}/.mf4-sylph-version"
	expected="${SYLPH_DB##*/}:${SYLPH_TAXDB##*/}"
	if database_current "$marker" "$expected" && [[ -s "$SYLPH_DB" && -s "$SYLPH_TAXDB" ]]; then
		return 0
	fi
	for file in "$SYLPH_DB" "$SYLPH_TAXDB"; do
		url="$(sylph_source_url "$file")"
		directory="${file%/*}"
		if [[ -s "$file" ]] && { ((REFRESH_DATABASES == 0)) || [[ -z "$url" ]]; }; then
			# e.g. downloaded by another installation that shares DBDir, or the user's own database
			echo "Using existing sylph file $file"
		elif [[ -z "$url" ]]; then
			echo "WARNING: $file (sylph_DB or sylph_taxDB in config.txt) does not exist and is not a file the" \
				"installer downloads (a GTDB R232 database of the sylph documentation, gtdb_r232_metadata.tsv.gz);" \
				"put it there yourself." >&2
			complete=0
		else
			echo "Downloading $url to $directory (the GTDB R232 sylph database is about 20 GB)"
			created=0
			[[ -d "$directory" ]] || created=1
			if ensure_writable_directory "$directory" && retry_command "sylph download of ${file##*/}" 5 15 \
				download_database_file "$url" "$file"; then
				share_database "$file"
				# a folder made here is opened like its files; an existing one keeps its permissions
				if ((created)); then
					chmod a+rx -- "$directory" 2>/dev/null || true
				fi
			else
				echo "WARNING: the download of $url failed; continuing without it (-profileSylph needs $file)." >&2
				complete=0
			fi
		fi
	done
	if ((complete)); then
		write_marker "$marker" "$expected"
	fi
	return 0
}

# The functional-annotation databases of helpers/install/funcDBs.pl ("funcDBs.pl table" lists them): KOfam,
# the AMRFinderPlus HMMs, mobileOG-db, CARD, VFDB, TCDB and CAZy (dbCAN). Each goes into the folder its config
# key names (by default DBDir/Funct/<database>/<version>/). funcDBs.pl downloads what is missing, writes the
# files the pipeline reads and builds their DIAMOND indices; it runs in MF4, which has wget, bzip2 and DIAMOND.
# A complete database is used as it is (--refresh-databases installs it again); one that fails, or whose
# config value funcDBs.pl does not accept (a file of another database), does not stop the installer.
install_functional_databases() {
	local config=$1 output row id name key version folder size licence value dir threads i
	local -a rows keys values
	if ! output="$(perl "$INSTdir/funcDBs.pl" table)"; then
		echo "WARNING: helpers/install/funcDBs.pl does not run; the functional databases are not installed." >&2
		return 0
	fi
	mapfile -t rows <<<"$output"
	keys=()
	for row in "${rows[@]}"; do
		IFS=$'\t' read -r id name key version folder size licence <<<"$row"
		keys+=("$key")
	done
	if ! output="$(perl "$INSTdir/configPath.pl" "$config" "${keys[@]}")"; then
		echo "WARNING: cannot read ${keys[*]} from $config; the functional databases are not installed." >&2
		return 0
	fi
	mapfile -t values <<<"$output"
	threads="$(nproc 2>/dev/null || echo 4)"
	if ((threads > 16)); then
		threads=16
	fi
	for i in "${!rows[@]}"; do
		IFS=$'\t' read -r id name key version folder size licence <<<"${rows[$i]}"
		value="${values[$i]:-}"
		if [[ -z "$value" ]]; then
			skip_database "$name" "$key"
			continue
		fi
		if ! dir="$(perl "$INSTdir/funcDBs.pl" dir "$id" "$value" 2>&1)"; then
			echo "WARNING: $dir The $name database is not installed." >&2
			continue
		fi
		if ((REFRESH_DATABASES == 0)) && perl "$INSTdir/funcDBs.pl" complete "$id" "$dir" >/dev/null 2>&1; then
			echo "Using existing $name database in $dir"
			continue
		fi
		echo "Installing $name $version in $dir ($size). Licence: $licence"
		if ensure_writable_directory "$dir" && retry_command "$name database installation" 3 15 \
			"$MAMBA_E" run -n MF4 perl "$INSTdir/funcDBs.pl" install "$id" "$dir" \
				--threads "$threads" --refresh "$REFRESH_DATABASES"; then
			share_database "$dir"
		else
			echo "WARNING: the $name database could not be installed in $dir ($key in config.txt); continuing without it." >&2
		fi
	done
	return 0
}

# eggNOG-mapper v3 is not on Bioconda: MF4.yml pip-installs a GitHub release, which also sets the version here.
EMAPPER_SPEC="$(sed -n 's/^[[:space:]]*-[[:space:]]*"\{0,1\}\(eggnog-mapper @ [^"]*\)"\{0,1\}[[:space:]]*$/\1/p' "$INSTdir/MF4.yml" | head -n 1)"
[[ -n "$EMAPPER_SPEC" ]] || die "No 'eggnog-mapper @ <release URL>' pip requirement found in $INSTdir/MF4.yml."
EMAPPER_VERSION="${EMAPPER_SPEC##*/v}"
EMAPPER_VERSION="${EMAPPER_VERSION%.tar.gz}"

# An earlier MF4 has eggNOG-mapper 2.x from Bioconda. The pip update replaces its files but leaves its conda record,
# which pins Python <3.12 and DIAMOND and lets conda later reinstall or delete files that now belong to v3.
# Removed before the update, so the record never covers v3 files.
remove_conda_eggnog_mapper() {
	local prefix
	env_exists MF4 || return 0
	prefix="$("$MAMBA_E" run -n MF4 sh -c 'printf "%s\n" "$CONDA_PREFIX"')" || return 0
	compgen -G "$prefix/conda-meta/eggnog-mapper-*.json" >/dev/null || return 0
	echo "Removing the Bioconda eggnog-mapper package from MF4 (replaced by eggNOG-mapper $EMAPPER_VERSION via pip)"
	"$MAMBA_E" remove --name MF4 -y --force eggnog-mapper >/dev/null \
		|| echo "WARNING: micromamba could not remove eggnog-mapper from MF4; dropping its package record." >&2
	# once pip has replaced the package's files (MF4 updated from MF4.yml outside this installer), micromamba
	# logs the removal but keeps the record: drop it, the files belong to the pip install
	if compgen -G "$prefix/conda-meta/eggnog-mapper-*.json" >/dev/null; then
		rm -f -- "$prefix"/conda-meta/eggnog-mapper-*.json
	fi
}

# installed eggNOG-mapper version, empty if missing or if its compiled (Cython) modules do not load
emapper_installed_version() {
	"$MAMBA_E" run -n MF4 python -c 'import eggnogmapper.annotator._codec, eggnogmapper.annotator._collect_inner
from eggnogmapper.version import __VERSION__
print(__VERSION__)' 2>/dev/null | tail -n 1
}

# pip leaves a requirement it considers satisfied untouched, also when its files were removed with the
# Bioconda package: reinstall unless the pinned version imports
ensure_eggnog_mapper() {
	local installed
	installed="$(emapper_installed_version || true)"
	if [[ "$installed" != "$EMAPPER_VERSION" ]]; then
		echo "Installing eggNOG-mapper $EMAPPER_VERSION in MF4 (found: ${installed:-none})"
		retry_command "eggNOG-mapper installation" 3 15 \
			"$MAMBA_E" run -n MF4 python -m pip install --force-reinstall --no-deps "$EMAPPER_SPEC" >/dev/null \
			|| die "eggNOG-mapper $EMAPPER_VERSION could not be installed in MF4."
		installed="$(emapper_installed_version || true)"
		[[ "$installed" == "$EMAPPER_VERSION" ]] \
			|| die "MF4 has eggNOG-mapper ${installed:-none} after reinstalling, expected $EMAPPER_VERSION."
	fi
	# 3.0.0-beta6 requires its built-in data dir (<site-packages>/data), which pip does not create:
	# download_eggnog_data.py fails even with --data_dir, emapper.py without --data_dir crashes
	# (eggnogdb/eggnog-mapper#612, fix proposed in #610)
	local default_dir
	default_dir="$("$MAMBA_E" run -n MF4 python -c 'from eggnogmapper.backends import resolve_backend, DEFAULT_BACKEND
print(resolve_backend(DEFAULT_BACKEND))' | tail -n 1)" \
		|| die "Could not locate the eggNOG-mapper default data directory in MF4."
	mkdir -p -- "$default_dir" || die "Could not create the eggNOG-mapper default data directory $default_dir."
	echo "Verified eggNOG-mapper $EMAPPER_VERSION in MF4"
}

# yoke (github.com/falklab/yoke) makes MGS.pl's per-MAG function tables. MF4.yml provides its dependencies;
# pip adds only yoke itself, outside MF4.yml, so a yoke that cannot be fetched never blocks the MF4 environment.
YOKE_VERSION="0.2.0"
YOKE_SPEC="yoke @ git+https://github.com/falklab/yoke.git@v$YOKE_VERSION"

# installed yoke version, empty if missing or if it does not import ("yoke --version" loads its dependencies)
yoke_installed_version() {
	"$MAMBA_E" run -n MF4 yoke --version 2>/dev/null | sed -n 's/^yoke //p' | tail -n 1
}

ensure_yoke() {
	local installed
	installed="$(yoke_installed_version || true)"
	if [[ "$installed" != "$YOKE_VERSION" ]]; then
		echo "Installing yoke $YOKE_VERSION in MF4 (found: ${installed:-none})"
		if ! retry_command "yoke installation" 3 15 \
				"$MAMBA_E" run -n MF4 python -m pip install --force-reinstall --no-deps "$YOKE_SPEC" >/dev/null; then
			echo "WARNING: yoke $YOKE_VERSION could not be installed in MF4; MGS function tables will fail until it is." \
				"Run geneCat.pl/MGS.pl with -funcTables 0 to skip them." >&2
			return 0
		fi
		installed="$(yoke_installed_version || true)"
		if [[ "$installed" != "$YOKE_VERSION" ]]; then
			echo "WARNING: MF4 has yoke ${installed:-none (it does not import)} after installing, expected $YOKE_VERSION." \
				"Check its dependencies in $INSTdir/MF4.yml with: $MAMBA_E run -n MF4 python -m pip check" >&2
			return 0
		fi
	fi
	echo "Verified yoke $YOKE_VERSION in MF4"
}

# MEGAHIT: Bioconda packages 1.2.9 and nothing newer. The upstream release below has no conda package and
# no binary. Among its changes: single-end reads were mapped once per thread in local assembly
# (voutcn/megahit#387). It is built with the compilers of MF4 (MF4.yml) and, once the new build passed
# MEGAHIT's own test, replaces the files of the Bioconda package in MF4. "megahit --version" still prints
# v1.2.9, so a marker records the release and the checksum of the installed megahit_core: a build that a
# later package update overwrote is made again. A failed build never stops the installer; MF4 then keeps
# the MEGAHIT it has.
MEGAHIT_TAG="r20261126"
MEGAHIT_SHA256="6a6568338b1dce943aad08e81eedc01fd6a2a573d062ce58e820b8d7bcfcd346"
MEGAHIT_FILES=(megahit megahit_core megahit_core_popcnt megahit_core_no_hw_accel megahit_toolkit)

# checksum of the megahit_core installed in the environment at $1, empty if there is none
megahit_core_checksum() {
	sha256sum -- "$1/bin/megahit_core" 2>/dev/null | cut -d ' ' -f 1
}

# megahit_build PREFIX WORKDIR: download, build and test in WORKDIR, then replace MEGAHIT in PREFIX
megahit_build() {
	local prefix=$1 work=$2 jobs file
	jobs="$(nproc 2>/dev/null || echo 2)"
	((jobs > 8)) && jobs=8
	echo "Downloading the MEGAHIT $MEGAHIT_TAG source"
	retry_command "MEGAHIT source download" 3 15 curl -fsSL --max-time 300 -o "$work/megahit.tar.gz" \
		"https://github.com/voutcn/megahit/archive/refs/tags/$MEGAHIT_TAG.tar.gz" || return 1
	if [[ "$(sha256sum -- "$work/megahit.tar.gz" | cut -d ' ' -f 1)" != "$MEGAHIT_SHA256" ]]; then
		echo "The downloaded MEGAHIT source does not have the expected checksum ($MEGAHIT_SHA256)."
		return 1
	fi
	mkdir -p -- "$work/src" || return 1
	tar -xzf "$work/megahit.tar.gz" -C "$work/src" --strip-components=1 || return 1
	"$MAMBA_E" run -n MF4 cmake -S "$work/src" -B "$work/build" -DCMAKE_BUILD_TYPE=Release \
		-DCMAKE_INSTALL_PREFIX="$work/inst" -DCMAKE_PREFIX_PATH="$prefix" || return 1
	"$MAMBA_E" run -n MF4 cmake --build "$work/build" -j "$jobs" || return 1
	"$MAMBA_E" run -n MF4 cmake --install "$work/build" || return 1
	for file in "${MEGAHIT_FILES[@]}"; do
		if [[ ! -e "$work/inst/bin/$file" ]]; then
			echo "The MEGAHIT build has no $file."
			return 1
		fi
	done
	echo "Testing the new MEGAHIT build"
	# --test assembles MEGAHIT's own test reads in a temporary directory, which it removes again
	"$MAMBA_E" run -n MF4 env TMPDIR="$work" "$work/inst/bin/megahit" --test --kmin-1pass -t "$jobs" || return 1
	# A package file in an environment is a hard link into micromamba's package cache: it is removed and
	# written anew, never written into.
	for file in "${MEGAHIT_FILES[@]}"; do
		rm -f -- "$prefix/bin/$file" || return 1
		cp -P -- "$work/inst/bin/$file" "$prefix/bin/$file" || return 1
	done
	rm -rf -- "$prefix/share/megahit" || return 1
	mkdir -p -- "$prefix/share" || return 1
	cp -R -- "$work/inst/share/megahit" "$prefix/share/megahit" || return 1
}

ensure_megahit() {
	local prefix marker work log="$MFdir/.install_megahit.log"
	prefix="$("$MAMBA_E" run -n MF4 sh -c 'printf "%s\n" "$CONDA_PREFIX"' 2>/dev/null)" || prefix=""
	if [[ -z "$prefix" || ! -d "$prefix/bin" ]]; then
		echo "WARNING: the MF4 environment could not be located; MEGAHIT $MEGAHIT_TAG was not built." >&2
		return 0
	fi
	marker="$prefix/share/mf4-megahit-build"
	if [[ -f "$marker" && "$(<"$marker")" == "$MEGAHIT_TAG $(megahit_core_checksum "$prefix" || true)" ]]; then
		echo "Verified MEGAHIT $MEGAHIT_TAG (built from source) in MF4"
		return 0
	fi
	echo "Building MEGAHIT $MEGAHIT_TAG from source in MF4 (Bioconda has only 1.2.9; this takes about 5 minutes)"
	if ! work="$(mktemp -d "${TMPDIR:-/tmp}/mf4-megahit.XXXXXX")"; then
		echo "WARNING: no temporary directory for the MEGAHIT build; MF4 keeps the MEGAHIT it has." >&2
		return 0
	fi
	if megahit_build "$prefix" "$work" >"$log" 2>&1; then
		printf '%s\n' "$MEGAHIT_TAG $(megahit_core_checksum "$prefix" || true)" > "$marker"
		rm -f -- "$log"
		echo "Installed MEGAHIT $MEGAHIT_TAG in MF4"
	else
		echo "WARNING: MEGAHIT $MEGAHIT_TAG could not be built; MF4 keeps the MEGAHIT it has (Bioconda 1.2.9" \
			"unless an earlier build is installed). Last lines of the log:" >&2
		tail -n 15 -- "$log" >&2
		echo "Full log: $log" >&2
	fi
	rm -rf -- "$work"
}

# best effort: name a newer eggNOG-mapper release than the one MF4.yml pins
report_newest_eggnog_mapper() {
	local newest
	command -v curl >/dev/null 2>&1 || return 0
	newest="$(curl -fsSL --max-time 15 'https://api.github.com/repos/eggnogdb/eggnog-mapper/releases?per_page=1' 2>/dev/null \
		| sed -n 's/^[[:space:]]*"tag_name":[[:space:]]*"\([^"]*\)".*/\1/p' | head -n 1)" || return 0
	if [[ -n "$newest" && "${newest#v}" != "$EMAPPER_VERSION" ]]; then
		echo "NOTE: the newest eggNOG-mapper release is $newest; MF4.yml installs $EMAPPER_VERSION. Update its pip line to switch."
	fi
}

echo "MATAFILER4 installer script"
echo "Using micromamba version: $("$MAMBA_E" --version)"

rm -f -- "$INSTdir/progsChecked.sto"
touch -- "$INSTALL_MARKER"
mkdir -p -- "$MFdir/gits"

if [[ -L "$MFdir/config.txt" && ! -e "$MFdir/config.txt" ]]; then
	die "$MFdir/config.txt is a broken symbolic link; repair or remove it before rerunning the installer."
fi

if [[ ! -e "$MFdir/config.txt" ]]; then
	if [[ ! -e "$MFdir/Mods/MATAFILERcfg.txt" ]]; then
		cp -- "$MFdir/Mods/config.old" "$MFdir/Mods/MATAFILERcfg.txt"
	fi
	ln -s -- "$MFdir/Mods/MATAFILERcfg.txt" "$MFdir/config.txt"
	echo "Created config.txt. Please review its local paths, first of all DBDir (where the databases go)."
fi

if find_in_bashrc "##------------> MG-TK ADDED"; then
	die "$HOME/.bashrc contains an obsolete pre-MATAFILER4 block. Remove that block and rerun the installer."
fi

if ! find_in_bashrc "##------------> MF4 ADDED"; then
	touch -- "$HOME/.bashrc"
	# shellcheck disable=SC2016  # These variables must remain literal in .bashrc.
	printf '\n\n##------------> MF4 ADDED <----------##\nexport MF4DIR=%q\nexport PERL5LIB="${PERL5LIB:+${PERL5LIB}:}${MF4DIR}"\n##------------> MF4 ADDED <----------##\n\n' \
		"$MFdir/" >> "$HOME/.bashrc"
	echo "Added MATAFILER4 paths to ~/.bashrc"
fi

# before any environment is built, so that a config the pipeline cannot read stops the installer early
check_database_dir "$MFdir/config.txt"
read_database_locations "$MFdir/config.txt"
echo "Databases go where config.txt puts them: Hostile ${HOSTILE_DB:-(not set)}, CheckM2 ${CM2_DIAMOND_DB:-(not set)}," \
	"MetaPhlAn ${METAPHLAN_DB:-(not set)}, mOTUs ${MOTUSDB:-(not set)}, GTDB-Tk ${GTDBTK_DB:-(not set)}," \
	"sylph ${SYLPH_DB:-(not set)}"

handle_legacy_environments
if ((CLEAN_INSTALL)); then
	echo "Clean installation: removing the MATAFILER4 environments to create them again (databases are kept)"
	remove_defined_environments
	rm -f -- "$MFdir"/.install_*.log
fi

export PIP_USER=false
export PIP_NO_CACHE_DIR=1

remove_conda_eggnog_mapper
ensure_environment MF4 "$INSTdir/MF4.yml"
verify_environment_tools MF4 "$INSTdir/MF4.yml" "ENA/SRA archive downloads" \
	wget pigz prefetch fasterq-dump vdb-validate
verify_environment_tools MF4 "$INSTdir/MF4.yml" "BGZF compression" bgzip
verify_environment_tools MF4 "$INSTdir/MF4.yml" "Protal profiling" \
	protal protal_profile_utils
verify_environment_tools MF4 "$INSTdir/MF4.yml" "mOTUs profiling" \
	motus vsearch
verify_environment_tools MF4 "$INSTdir/MF4.yml" "sylph profiling" \
	sylph sylph-tax
ensure_eggnog_mapper
report_newest_eggnog_mapper
ensure_yoke
ensure_megahit

if [[ -z "$HOSTILE_DB" ]]; then
	skip_database Hostile hostileDB
elif ((REFRESH_DATABASES == 0)) && [[ -s "$HOSTILE_DB/human-t2t-hla.mmi" ]]; then
	# e.g. downloaded by another installation that shares DBDir
	echo "Using existing Hostile human reference database in $HOSTILE_DB"
elif "$MAMBA_E" run -n MF4 hostile --help >/dev/null 2>&1; then
	echo "Installing/updating the Hostile human reference database in $HOSTILE_DB"
	if ensure_writable_directory "$HOSTILE_DB" && retry_command "Hostile database download" 5 15 \
		env HOSTILE_CACHE_DIR="$HOSTILE_DB" \
		"$MAMBA_E" run -n MF4 hostile index fetch --name human-t2t-hla; then
		share_database "$HOSTILE_DB"
	else
		echo "WARNING: Hostile database installation failed; continuing without updating it." >&2
	fi
fi

ensure_environment MF4gtdbtk "$INSTdir/GTDBTK.yml"
ensure_environment MF4semibin "$INSTdir/SemiBin.yml"
# Clair3 (-SNPcaller CL3): a failure does not stop the installer, the other consensus callers do not need it
ensure_optional_environment MF4clair3 "$INSTdir/clair3.yml"
ensure_genomeface_environment
ensure_environment MF4scgbinner "$INSTdir/SCGBinner.yml"
# SCGBinner's PyTorch is the pip wheel in SCGBinner.yml, not a conda dependency
"$MAMBA_E" run -n MF4scgbinner python -m pip show torch >/dev/null 2>&1 \
	|| die "PyTorch is missing from MF4scgbinner. Check the pip section of $INSTdir/SCGBinner.yml and rerun the installer."
ensure_environment MF4checkm2 "$INSTdir/checkm2.yml"
# MATAFILER's R scripts run in MF4checkm2 (secScripts/R_scripts/)
"$MAMBA_E" run -n MF4checkm2 Rscript --vanilla -e \
	'suppressPackageStartupMessages({library(ggtree); library(phytools); library(cowplot); library(rmarkdown)})'

# database versions follow the tool versions the definitions pin
CHECKM2_VERSION="$(yml_pin "$INSTdir/checkm2.yml" checkm2)"
METAPHLAN_VERSION="$(yml_pin "$INSTdir/checkm2.yml" metaphlan)"
MOTUS_VERSION="$(yml_pin "$INSTdir/MF4.yml" motus)"
[[ -n "$CHECKM2_VERSION" && -n "$METAPHLAN_VERSION" && -n "$MOTUS_VERSION" ]] \
	|| die "CheckM2, MetaPhlAn or mOTUs is not pinned in checkm2.yml/MF4.yml."
MOTUS_VERSION="$(installed_tool_version MF4 motus "$MOTUS_VERSION")"
MOTUS_DB_VERSION="$(database_folder motus "$MOTUS_VERSION")"
MOTUS_DB_VERSION="${MOTUS_DB_VERSION#db_v}"
CM2_MARKER="${CM2_DIAMOND_DB%/*}/.mf4-checkm2-version"
MP4_MARKER="$MP4DB/.mf4-metaphlan-version"
MOTUS_MARKER="$MOTUSDB/.mf4-motus-version"

CHECKM2_VERSION="$(installed_tool_version MF4checkm2 checkm2 "$CHECKM2_VERSION")"
if [[ -z "$CM2_DIAMOND_DB" ]]; then
	skip_database CheckM2 checkm2DB
elif ! database_current "$CM2_MARKER" "$CHECKM2_VERSION"; then
	[[ -f "$CM2_DIAMOND_DB" ]] || adopt_database checkm2 "$CM2_DIAMOND_DB"
	if ! database_fits checkm2 "$CHECKM2_VERSION" "$CM2_DIAMOND_DB"; then
		echo "WARNING: not installing CheckM2 $CHECKM2_VERSION's database into a folder for another version." \
			"Set checkm2DB in config.txt to [DBDir]/CM2/$(database_folder checkm2 "$CHECKM2_VERSION")/CheckM2_database/uniref100.KO.1.dmnd." >&2
	elif ((REFRESH_DATABASES == 0)) && [[ -f "$CM2_DIAMOND_DB" ]] && \
		"$MAMBA_E" run -n MF4checkm2 checkm2 database --setdblocation "$CM2_DIAMOND_DB"; then
		echo "Using existing CheckM2 database at $CM2_DIAMOND_DB"
		write_marker "$CM2_MARKER" "$CHECKM2_VERSION"
	elif [[ -z "$CM2DB" ]]; then
		echo "WARNING: checkm2DB in config.txt ($CM2_DIAMOND_DB) is not in a CheckM2_database directory," \
			"where 'checkm2 database --download' puts it; download the CheckM2 database there yourself." >&2
	else
		echo "Installing CheckM2 $CHECKM2_VERSION database in $CM2DB"
		if ensure_writable_directory "$CM2DB" && retry_command "CheckM2 database download" 5 15 \
			"$MAMBA_E" run -n MF4checkm2 checkm2 database --download --path "$CM2DB"; then
			if [[ -f "$CM2_DIAMOND_DB" ]]; then
				share_database "$CM2DB"
				write_marker "$CM2_MARKER" "$CHECKM2_VERSION"
			else
				echo "WARNING: the CheckM2 download did not create $CM2_DIAMOND_DB (checkm2DB in config.txt);" \
					"check the file name in ${CM2_DIAMOND_DB%/*}/ and set checkm2DB to it." >&2
			fi
		else
			echo "WARNING: CheckM2 database installation failed; continuing without updating it." >&2
		fi
	fi
fi

if [[ -z "$MP4DB" ]]; then
	skip_database MetaPhlAn metPhl2_db
elif ! database_current "$MP4_MARKER" "$METAPHLAN_VERSION:$METAPHLAN_DB_INDEX"; then
	if ((REFRESH_DATABASES == 0)) && [[ -f "$MP4DB/$METAPHLAN_DB_INDEX.pkl" ]]; then
		# e.g. downloaded by another installation that shares DBDir
		echo "Using existing MetaPhlAn database $METAPHLAN_DB_INDEX in $MP4DB"
		write_marker "$MP4_MARKER" "$METAPHLAN_VERSION:$METAPHLAN_DB_INDEX"
	else
		echo "Installing MetaPhlAn $METAPHLAN_VERSION database $METAPHLAN_DB_INDEX in $MP4DB"
		if ensure_writable_directory "$MP4DB" && retry_command "MetaPhlAn database download" 5 15 \
			"$MAMBA_E" run -n MF4checkm2 metaphlan --install --db_dir "$MP4DB" --index "$METAPHLAN_DB_INDEX"; then
			share_database "$MP4DB"
			write_marker "$MP4_MARKER" "$METAPHLAN_VERSION:$METAPHLAN_DB_INDEX"
		else
			echo "WARNING: MetaPhlAn database installation failed; continuing without updating it." >&2
			if [[ -e "$MP4DB" ]]; then
				stat -c 'MetaPhlAn database directory: mode=%A owner=%U group=%G path=%n' -- "$MP4DB" >&2 || true
			fi
		fi
	fi
fi

if [[ -z "$MOTUSDB" ]]; then
	skip_database mOTUs motus2_DB
elif ! database_current "$MOTUS_MARKER" "$MOTUS_VERSION:$MOTUS_DB_VERSION"; then
	[[ -e "$MOTUSDB/db_mOTU" ]] || adopt_database motus "$MOTUSDB"
	if ! database_fits motus "$MOTUS_VERSION" "$MOTUSDB"; then
		echo "WARNING: not installing mOTUs $MOTUS_VERSION's database into a folder for another version." \
			"Set motus2_DB in config.txt to [DBDir]/mOTUs/$(database_folder motus "$MOTUS_VERSION")." >&2
	elif ((REFRESH_DATABASES == 0)) && motus_database_present "$MOTUSDB"; then
		echo "Using existing mOTUs $MOTUS_DB_VERSION database at $MOTUSDB"
		write_marker "$MOTUS_MARKER" "$MOTUS_VERSION:$MOTUS_DB_VERSION"
	elif [[ -L "$MOTUSDB/db_mOTU" ]]; then
		# downloadMGDB -f would delete the database it links to, which other installations may use
		echo "WARNING: $MOTUSDB/db_mOTU links to an existing mOTUs database; not downloading over it." >&2
	else
		echo "Installing mOTUs $MOTUS_VERSION database $MOTUS_DB_VERSION in $MOTUSDB"
		motus_download=("$MAMBA_E" run -n MF4 motus downloadMGDB -db "$MOTUSDB")
		if [[ -d "$MOTUSDB/db_mOTU" ]]; then
			motus_download+=(-f)
		fi
		if ensure_writable_directory "$MOTUSDB" && retry_command "mOTUs database download" 5 15 \
			"${motus_download[@]}" && motus_database_present "$MOTUSDB"; then
			share_database "$MOTUSDB"
			write_marker "$MOTUS_MARKER" "$MOTUS_VERSION:$MOTUS_DB_VERSION"
		else
			echo "WARNING: mOTUs database installation failed; continuing without updating it." >&2
		fi
	fi
fi

install_sylph_database
install_functional_databases "$MFdir/config.txt"

# GTDB-Tk data is installed with get_gtdb.pl (about 110 GB); here it is only checked
if [[ -z "$GTDBTK_DB" ]]; then
	echo "NOTE: GTDBtk_DB is not set in config.txt; MAG classification with GTDB-Tk needs it." >&2
else
	GTDBTK_VERSION="$(installed_tool_version MF4gtdbtk gtdbtk "$(yml_pin "$INSTdir/GTDBTK.yml" gtdbtk)")"
	[[ -d "$GTDBTK_DB" ]] || adopt_database gtdbtk "$GTDBTK_DB"
	if [[ -d "$GTDBTK_DB" ]]; then
		database_fits gtdbtk "$GTDBTK_VERSION" "$GTDBTK_DB" \
			|| echo "WARNING: set GTDBtk_DB in config.txt to the $(database_folder gtdbtk "$GTDBTK_VERSION") data" \
				"(helpers/install/get_gtdb.pl ... --tk split installs it)." >&2
	else
		echo "NOTE: no GTDB-Tk data at $GTDBTK_DB (GTDBtk_DB). GTDB-Tk $GTDBTK_VERSION needs the" \
			"$(database_folder gtdbtk "$GTDBTK_VERSION") data; see the get_gtdb.pl command below."
	fi
fi

# GTDB marker HMMs for the marker genes of every assembly (ContigStats G), and the
# libraries they compete with as in GTDB-Tk (all TIGRFAMs, the Pfam families of the marker
# clans): MATAFILER4 cuts them (GTDBmarkerHMMs, about 700 MB) out of the Pfam and TIGRFAM
# libraries of installed GTDB-Tk data, else out of Pfam 33.1 and TIGRFAMs 15.0 (about
# 370 MB of downloads, not kept).
if ! perl "$MFdir/helpers/install/gtdbMarkerHMMs.pl" -config "$MFdir/config.txt"; then
	echo "WARNING: the GTDB marker HMMs could not be installed. Assemblies get no GTDB marker genes" \
		"until 'perl $MFdir/helpers/install/gtdbMarkerHMMs.pl' succeeds." >&2
fi

ensure_environment MF4phylo "$INSTdir/phylo.yml"
verify_environment_tools MF4phylo "$INSTdir/phylo.yml" "BGZF compression" bgzip

if ((CLEAN_INSTALL)); then
	clean_package_cache
fi

echo
echo "How to download GTDB and GTDB-Tk databases"
echo
GTDB_RELEASE="$(database_folder gtdbtk "${GTDBTK_VERSION:-$(yml_pin "$INSTdir/GTDBTK.yml" gtdbtk)}" | sed -n 's/^r\([0-9]*\).*/\1/p')"
GTDB_RELEASE="${GTDB_RELEASE:-226}"
echo "These databases are required for MAG classification. For example (GTDB-Tk data into"
echo "gtdb/$(database_folder gtdbtk "${GTDBTK_VERSION:-$(yml_pin "$INSTdir/GTDBTK.yml" gtdbtk)}")/ of the -d directory):"
echo "    helpers/install/get_gtdb.pl all -v $GTDB_RELEASE -t /path/to/download -d <DBDir>/MarkerG/GTDB_r${GTDB_RELEASE}_MGTK --tk split"
echo "Run 'helpers/install/get_gtdb.pl -h' for all options."
echo
echo "How to download the eggNOG-mapper database"
echo
echo "eggNOG-mapper $EMAPPER_VERSION needs the eggNOG 7 data (about 45 GB) in the eggNOGm_path_DB directory"
echo "of config.txt (default [DBDir]/Funct/eggNOGmapper/v3.0/). For example:"
echo "    mkdir -p /path/to/DBDir/Funct/eggNOGmapper/v3.0/"
echo "    micromamba run -n MF4 download_eggnog_data.py -y --data_dir /path/to/DBDir/Funct/eggNOGmapper/v3.0/"
echo
echo "Finished MATAFILER4 installation."
echo "Activate the main environment with: micromamba activate MF4"
echo "Then verify the installation with: ./MATAF4.pl -checkInstall"

exit 0
