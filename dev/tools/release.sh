#!/bin/bash
# Release FEASST. Dry run by default: pushes to origin under release-test/ and test- names, makes a
# GitHub prerelease there, smoke-tests a pip install of the sdist and uploads it to testpypi.
# Only --publish touches usnistgov/feasst (code, nist-pages, GitHub release) and pypi.
#
#   dev/tools/release.sh 0.25.23.dev1        # dry run: use .devN, testpypi refuses a version twice
#   dev/tools/release.sh 0.25.23 --publish   # real release
#   dev/tools/release.sh 0.25.23.dev1 --from wheels   # rerun from a step, reusing .release (--from list)
#   dev/tools/release.sh 0.25.23.dev2 --quick         # dry run: bump, sdist (no html), testpypi; then stop
#
# A run records its finished steps in .release-state. Run the same version again (same commit)
# to resume after the last finished step, e.g., after fixing a tool or network problem.
# A fix to the code needs a new commit and a fresh run (new .devN).
#
# Before running: write the change log section "vOLD to vVERSION" in plugin/change_log.rst (changes that
# may affect older scripts, then brief "New features") and commit. It becomes the GitHub release notes
# (dev/tools/release_notes.py), after the one-line release message.
# Optional: podman (sudo apt install podman) lets it build and test on other distros (test_containers.sh).
# Work happens in worktrees .release (code) and .release-pages (nist-pages); your checkout is untouched.
# They are kept for inspection; the next run offers to remove them.
#
# One-time setup per machine (gh >= 2.40; each account owns one repo):
#   gh auth login                                 # once per GitHub account; skip uploading an SSH key
#   git config release.dryRepo <owner/repo for dry runs>
#   git config release.dryUser <account for that repo>
#   git config release.publishUser <account for usnistgov/feasst>
#   git remote add usnistgov git@github-usnistgov:usnistgov/feasst.git   # ssh host alias picks the key
set -euEo pipefail
trap 'echo "ERROR: release.sh failed at line $LINENO: $BASH_COMMAND" >&2' ERR

steps=(build_test bump interface html pages tag sdist test_sdist wheels testpypi assets push gh_release pypi)
usage="usage: dev/tools/release.sh VERSION [--publish] [--from STEP|list] [--quick]"
new=${1:?$usage}; shift
mode=dry; from=; quick=
while [[ $# -gt 0 ]]; do
  case $1 in
    --publish) mode=--publish; shift ;;
    --quick) quick=1; shift ;;
    --from) from=${2:?$usage}; shift 2 ;;
    *) echo "$usage" >&2; exit 2 ;;
  esac
done
if [[ $from == list ]]; then echo "${steps[*]}"; exit 0; fi
# --quick: only what the testpypi page needs (e.g., to check the description)
quick_skip=" build_test interface pages tag test_sdist wheels "
index() { local i; for i in "${!steps[@]}"; do [[ ${steps[$i]} == "$1" ]] && { echo "$i"; return; }; done; echo -1; }
[[ -z $from || $(index "$from") -ge 0 ]] || { echo "unknown step $from; steps: ${steps[*]}" >&2; exit 2; }
repo=$(git rev-parse --show-toplevel)
old=$(git describe --tags --abbrev=0 --match 'v*' | sed 's/^v//')

if [[ $mode == --publish ]]; then
  remote=usnistgov; code_ref=main; pages_ref=nist-pages; tp=
  gh_repo=usnistgov/feasst; gh_user=$(git config release.publishUser || true); gh_flags=--latest
else
  remote=origin; code_ref=release-test/v$new; pages_ref=release-test/nist-pages-v$new; tp=test-
  gh_repo=$(git config release.dryRepo || true); gh_user=$(git config release.dryUser || true); gh_flags=--prerelease
fi

step() { echo; echo "=== $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
confirm() { read -rp "$* [y/N] " a; [[ $a == y ]] || die "aborted"; }
clean() { [[ -z $(git status --porcelain --untracked-files=no) ]] || { git status --short; die "uncommitted changes in $PWD"; }; }

# Progress of a run: key=value lines; done=STEP after each finished step.
state=$repo/.release-state
get() { sed -n "s/^$1=//p" "$state" 2>/dev/null | tail -1; }
save() { printf '%s=%s\n' "$1" "$2" >> "$state"; }
first_not_done() { local s; for s in "${steps[@]}"; do grep -qx "done=$s" "$state" || { echo "$s"; return; }; done; echo end; }
start=0   # index of the first step to run
run_step() {   # run_step NAME "TITLE" FUNCTION
  if [[ $(index "$1") -lt $start ]]; then echo; echo "=== (skipped, done) $2"; return; fi
  if [[ -n $quick && $quick_skip == *" $1 "* ]]; then echo; echo "=== (skipped, --quick) $2"; return; fi
  step "$2"; "$3"; save done "$1"
}

step "Preflight: $old -> $new ($([[ -n $tp ]] && echo DRY RUN || echo PUBLISH))"
[[ -z $quick || $mode == dry ]] || die "--quick is only for dry runs"
[[ $new =~ ^[0-9]+\.[0-9]+\.[0-9]+(\.[0-9]+|\.dev[0-9]+|\.post[0-9]+)?$ ]] || die "bad version $new"
cd "$repo"; clean
head=$(git rev-parse HEAD)
same_run=
[[ -f $state && -d .release && $(get version) == "$new" && $(get mode) == "$mode" ]] && same_run=1
if [[ -n $from ]]; then
  [[ -n $same_run ]] || die "--from needs .release from an earlier run of $new ($mode)"
  [[ $(get head) == "$head" ]] || echo "Note: .release is from commit $(get head), not HEAD $head"
  start=$(index "$from")
  # forget the steps from here on, so a later resume repeats them too
  grep -v -x -E "done=($(IFS='|'; echo "${steps[*]:$start}"))" "$state" > "$state.tmp" || true
  mv "$state.tmp" "$state"
elif [[ -n $same_run && $(get head) == "$head" && $(first_not_done) != end ]]; then
  next=$(first_not_done)
  read -rp "Resume the $new run at step '$next' (steps: ${steps[*]})? [Y/n] " a
  [[ $a == n ]] || start=$(index "$next")
fi
resume=; [[ $start -gt 0 ]] && resume=1

if [[ -z $resume ]]; then
  for t in "${tp}v$new" "${tp}html-v$new"; do ! git rev-parse -q --verify "refs/tags/$t" >/dev/null || die "tag $t exists"; done
  if [[ -e .release || -e .release-pages ]]; then
    confirm "Remove worktrees .release and .release-pages from the last run?"
    git worktree remove --force .release 2>/dev/null || true
    git worktree remove --force .release-pages 2>/dev/null || true
    rm -rf .release .release-pages; git worktree prune
  fi
fi
python3 -c "import build, twine, dictdiffer, readme_renderer.markdown, cmarkgfm" || die "pip install build twine dictdiffer 'readme_renderer[md]'"
if [[ -z $quick ]]; then
  command -v cibuildwheel >/dev/null || die "pip install cibuildwheel (builds the wheels; needs python >= 3.11)"
  # an old cibuildwheel quietly skips pythons it does not know (e.g., 3.14 needs >= 3)
  cibuildwheel --platform linux --print-build-identifiers | grep -q '^cp314-' \
    || die "pip install -U cibuildwheel (this one cannot build python 3.14 wheels)"
  command -v podman >/dev/null || die "sudo apt install podman (cibuildwheel runs the wheel builds in it)"
fi
git remote get-url "$remote" >/dev/null || die "git remote add usnistgov git@github-usnistgov:usnistgov/feasst.git"
[[ -n $gh_repo ]] || die "set the repo for dry runs: git config release.dryRepo <owner/repo>"
[[ -n $gh_user ]] || die "set the GitHub account: git config release.$([[ -n $tp ]] && echo dryUser || echo publishUser) <account>"
token=$(gh auth token --user "$gh_user" 2>/dev/null) || die "install gh >= 2.40 and run gh auth login for $gh_user"
if [[ -z $resume ]]; then
  run_containers=n
  [[ -n $quick ]] || read -rp "Test the sdist on other Linux distros with dev/tools/test_containers.sh (minutes per distro; else on this machine only)? [y/N] " run_containers
  rm -f "$state"; save version "$new"; save mode "$mode"; save head "$head"; save run_containers "$run_containers"
  git worktree add --detach .release HEAD
  git worktree add --detach .release-pages nist-pages
else
  run_containers=$(get run_containers); msg=$(get msg)
  echo "Resuming at step '${steps[$start]}' in .release (logs of earlier steps are kept there)"
fi
cd .release
docs=("assets/feasst-$new-html.tar.gz#Documentation (HTML, tar.gz)" "assets/feasst-$new-html.zip#Documentation (HTML, zip)")
notes() { printf '%s\n\n' "$msg"; python3 dev/tools/release_notes.py "$new"; }
python3 dev/tools/release_notes.py "$new" > /dev/null || die "write the change log for $new in plugin/change_log.rst and commit"

build_test() {
  mkdir -p build
  (cd build && cmake -DUSE_GTEST=ON -DUSE_PIP=OFF -DUSE_PYBIND11=OFF -DUSE_LTO=OFF -DEV=ON \
     -DCMAKE_EXE_LINKER_FLAGS=-Wl,--no-as-needed .. > cmake.log && make -j"$(nproc)" unittest > make.log)
  python3 dev/tools/unittest_parallel.py --build build
  python3 dev/tools/check_generated.py
  (cd build && python3 ../dev/tools/depend.py -s ../ > /dev/null)
  clean
}

bump() {
  sed -i "s/^set(FEASST_VERSION .*)/set(FEASST_VERSION $new)/" CMakeLists.txt
  sed -i "s/^version = \".*\"/version = \"$new\"/" pyproject.toml
  test "$(grep -hF "$new" CMakeLists.txt pyproject.toml | wc -l)" -eq 2 || die "version bump failed"
}

interface() {
  (cd build && python3 ../dev/tools/analyze_public_interface.py -p "$repo/dev/v$new" -c "$repo/dev/v$old" \
     -d public_description.json -o public_particles.txt | sed -n '/differences/,$p')
  confirm "Interface changes OK?"
}

html() {
  if [[ -n $quick ]]; then
    mkdir -p build-html   # cmake regenerates README_pypi.md and pyproject.toml with the new version
    (cd build-html && cmake -DUSE_PIP=OFF -DUSE_SPHINX=ON .. > cmake.log)
    git add -u; git diff --cached --quiet || git commit -qm "v$new"
    clean; return
  fi
  mkdir -p build-html
  (cd build-html && cmake -DUSE_PIP=OFF -DUSE_SPHINX=ON .. > cmake.log && make html > html.log 2>&1)
  known='_arguments.rst: WARNING: document|_arguments.rst:4: WARNING: Duplicate|^Declaration is|WARNING: Duplicate C\+\+ declaration, also defined|README.rst: WARNING: document isn.t included in any toctree|warning: The following parameters? of feasst::|_skbuild|/plugin/(mpi|netcdf|fftw|xtc)/'   # last: optional plugins not in doxygen
  if grep -E 'WARNING|ERROR|warning:' build-html/html.log | grep -vE "$known"; then die "unexpected html warnings above"; fi
  test -s build-html/html/_static/mathjax/tex-svg.js || die "MathJax was not downloaded (see build-html/cmake.log), so equations are not shown offline"
  rm -rf build-html/html/_skbuild
  git add -u   # version bump plus README.rst, pyproject.toml regenerated by sphinx cmake
  git diff --cached --quiet || git commit -qm "v$new"
  clean
}

pages() {
  # Remove the old site first, so that pages that are no longer built do not stay online
  # (search engines returned a page from 0.25.8). Their addresses redirect, because papers may link to them.
  (cd ../.release-pages && git ls-files -z -- . ':!.gitignore' ':!.nojekyll' | xargs -0 rm -f)
  cp -r build-html/html/. ../.release-pages/
  (cd ../.release-pages && git ls-files -z --deleted -- '*.html' | while IFS= read -r -d '' page; do
    mkdir -p "$(dirname "$page")"
    echo '<!DOCTYPE html><title>FEASST</title><link rel="canonical" href="https://feasst.nist.gov/"><meta http-equiv="refresh" content="0; url=https://feasst.nist.gov/">This page has moved to <a href="https://feasst.nist.gov/">https://feasst.nist.gov</a>' > "$page"
  done)
  (cd ../.release-pages && git add -A && git add -f llms.txt && { git diff --cached --quiet || git commit -qm "$new"; } \
     && git tag -a "${tp}html-v$new" -m "html for $new")
}

tag() {
  read -rp "One-line release message for tag ${tp}v$new: " msg
  git tag -a "${tp}v$new" -m "$msg"
  save msg "$msg"
}

sdist() {
  rm -rf html _skbuild dist && mkdir html
  if [[ -z $quick ]]; then
    git archive "${tp}html-v$new" | tar -x -C html
    test -f html/index.html || die "html missing"
  fi
  ! grep -q '^log.basicConfig' src/feasst/menu.py || die "disable logging in src/feasst/menu.py"
  CMAKE_BUILD_PARALLEL_LEVEL=$(nproc) python3 -m build --sdist > build_sdist.log
  python3 -m twine check dist/*
  ! tar tzf dist/*.tar.gz | grep -q "/html/" || die "html in sdist (the docs go in the release assets)"
  # the PyPI description must render (PyPI shows raw text if it does not)
  python3 -m readme_renderer README_pypi.md -o /dev/null || die "README_pypi.md does not render"
}

test_sdist() {
  if [[ $run_containers == y ]]; then
    echo "pip install on other Linux distros (logs: $repo/.containers)"
    CONTAINERS_DIR="$repo/.containers" dev/tools/test_containers.sh --sdist dist/*.tar.gz \
      || die "container tests failed"
  else
    echo "pip install on this machine (takes minutes; log: .release/pip_install.log)"
    local venv; venv=$(mktemp -d); python3 -m venv "$venv"
    CMAKE_BUILD_PARALLEL_LEVEL=$(nproc) "$venv/bin/pip" install dist/*.tar.gz > pip_install.log 2>&1 \
      || { tail -30 pip_install.log; die "pip install of sdist failed"; }
    PATH="$venv/bin:$PATH" dev/tools/test_install.sh "$new" > install_test.log 2>&1 \
      || { tail -30 install_test.log; die "installed feasst failed its checks (log: .release/install_test.log)"; }
    rm -rf "$venv"
  fi
}

wheels() {
  # each wheel is installed and checked with dev/tools/test_install.sh (pyproject.toml)
  rm -f dist/*.whl
  CIBW_CONTAINER_ENGINE=podman CMAKE_BUILD_PARALLEL_LEVEL=$(nproc) \
    cibuildwheel --platform linux --output-dir dist dist/feasst-"$new".tar.gz > cibuildwheel.log 2>&1 \
    || { tail -30 cibuildwheel.log; die "wheel build failed (log: .release/cibuildwheel.log)"; }
  # one wheel per python in [tool.cibuildwheel] build (a too old cibuildwheel skips new pythons)
  local want; want=$(grep -m1 '^build = ' pyproject.toml | grep -o 'cp[0-9]*-' | wc -l)
  [[ $(ls dist/*.whl | wc -l) -eq $want ]] || { ls dist/*.whl; die "expected $want wheels"; }
  python3 -m twine check dist/*
}

testpypi() {
  [[ -n $tp ]] || { echo "not for --publish"; return; }
  ls -lh dist/; confirm "Upload dist/* to testpypi?"
  python3 -m twine upload --skip-existing --repository testpypi dist/*
}

assets() {
  rm -rf assets stage && mkdir -p assets stage
  cp -r html "stage/feasst-$new-html"   # html/ was filled from the pages tag by sdist()
  test -f "stage/feasst-$new-html/index.html" || die "html missing from documentation archive"
  tar -czf "assets/feasst-$new-html.tar.gz" -C stage "feasst-$new-html"
  (cd stage && zip -qr "../assets/feasst-$new-html.zip" "feasst-$new-html")
}

review() {
  git log --oneline -20 "v$old..HEAD"
  git -C ../.release-pages show --shortstat --oneline HEAD
  ls -lh dist/ assets/
  echo "Will run (steps not yet done):"
  echo "  git push $remote HEAD:refs/heads/$code_ref <pages>:refs/heads/$pages_ref ${tp}v$new ${tp}html-v$new"
  echo "  gh release create ${tp}v$new assets/feasst-$new-html.{tar.gz,zip} (labeled Documentation) --repo $gh_repo --notes-file - $gh_flags   # as $gh_user"
  echo "Release notes:"; notes | sed 's/^/  | /'
  [[ -n $tp ]] || echo "  twine upload --repository pypi dist/*"
  if [[ -z $tp ]]; then read -rp "PUBLISH to usnistgov, GitHub release and pypi. Type the version to continue: " a; [[ $a == "$new" ]] || die aborted
  else confirm "Push dry run?"; fi
}

push() {
  local pages; pages=$(git -C ../.release-pages rev-parse HEAD)
  git push "$remote" "HEAD:refs/heads/$code_ref" "$pages:refs/heads/$pages_ref" "${tp}v$new" "${tp}html-v$new"
}

gh_release() {
  GH_TOKEN=$token gh release create "${tp}v$new" "${docs[@]}" --repo "$gh_repo" --title "FEASST $new" \
    --notes-file <(notes) --verify-tag $gh_flags
}

pypi() {
  [[ -z $tp ]] || { echo "not for a dry run"; return; }
  python3 -m twine upload --repository pypi dist/*   # prompts for token (no [pypi] in ~/.pypirc)
}

run_step build_test "Build and unit test" build_test
run_step bump "Bump version" bump
run_step interface "Public interface changes since $old (document in plugin/change_log.rst)" interface
run_step html "Build html (log: .release/build-html/html.log)" html
run_step pages "Commit html to nist-pages" pages
run_step tag "Tag code" tag
run_step sdist "Build sdist" sdist
run_step test_sdist "pip install the sdist" test_sdist
run_step wheels "Build wheels from the sdist (manylinux x86_64, one per python; log: .release/cibuildwheel.log)" wheels
run_step testpypi "Upload to testpypi" testpypi
if [[ -n $quick ]]; then
  rm -f "$state"
  step "Done (--quick): sdist on testpypi, nothing pushed or tagged"
  echo "  https://test.pypi.org/project/feasst/$new/"
  exit 0
fi
run_step assets "Build documentation archives (GitHub adds the source code archives itself)" assets
if [[ $start -le $(index push) ]]; then step "Review"; review; fi
run_step push "Push code, html and tags" push
run_step gh_release "GitHub release" gh_release
run_step pypi "Upload to pypi" pypi
rm -f "$state"

step "Done. Follow-ups:"
cat <<EOF
  Release: https://github.com/$gh_repo/releases/tag/${tp}v$new
  git merge --ff-only ${tp}v$new                 # bring version commit into your branch (not for dry run)
  Fresh install test (e.g. wsl --unregister/--install Ubuntu-26.04; sudo apt update && sudo apt upgrade):
    pip3 install $([[ -n $tp ]] && echo "--index-url https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple ")feasst==$new
    feasst-menu
  Clean up a dry run:
    GH_TOKEN=\$(gh auth token --user $gh_user) gh release delete ${tp}v$new --repo $gh_repo --yes
    git push origin --delete $code_ref $pages_ref ${tp}v$new ${tp}html-v$new
    git tag -d ${tp}v$new ${tp}html-v$new
EOF
