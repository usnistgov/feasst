#!/bin/bash
exit # Do not run this script. Not ready to automate.

new_version=0.26.0
old_version=0.25.21

# quick test build
mkdir build
pushd build
  cmake -DUSE_PIP=OFF -DUSE_GTEST=ON -DEV=ON ..
  make -j16
  ./bin/unittest --gtest_filter=-*LONG || exit 1
  python ../dev/tools/depend.py -s ../
  if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
    echo "git has uncommitted changes:"; git status --short; exit 1
  fi
popd

# bump version number
sed -i "s/^set(FEASST_VERSION .*)/set(FEASST_VERSION $new_version)/" CMakeLists.txt
sed -i "s/^version = \".*\"/version = \"$new_version\"/" pyproject.toml
test "$(grep -hF "$new_version" CMakeLists.txt pyproject.toml | wc -l)" -eq 2 || exit 1

# check public interface to document in plugin/text_interface
python ../dev/tools/analyze_public_interface.py -o ../dev/v$new_version -c ../dev/v$old_version

# update html and nist-pages
# tag commit

# update nist-pages
pushd build
  cmake -DUSE_PIP=OFF -DUSE_SPHINX=ON ..
  make html > tt 2>&1
  grep -v "_arguments.rst: WARNING: document" tt | grep -v "_arguments.rst:4: WARNING: Duplicate"  | grep -v "^Declaration is" | grep -v "WARNING: Duplicate C++ declaration, also defined" | grep -v "/home/$LOGNAME/feasst/README.rst: WARNING: document isn't included in any toctree" | grep -v "warning: The following parameters of feasst::" | grep -v "warning: The following parameter of feasst::" | grep -v "_skbuild"
  # check for warnings from grep
  # to reiterate within build
  # cd ..; rm -r build/*; cd build; cmake -DUSE_PIP=OFF -DUSE_SPHINX=ON ..; make html > tt 2>&1
  rm -r html/_skbuild
popd build
rm -rf html && cp -r build/html html
git checkout nist-pages
cp -r html/* .
git status
echo "Press [Enter] to commit with message: $new_version?"
read -rs
git commit -a -m "$new_version"
git tag -a "html-$new_version" -m "html for $new_version"
# git push origin "html-$version"
#git checkout $branch

## update pypi https://packaging.python.org/en/latest/tutorials/packaging-projects/
# !!! Make sure log is disabled in feasst-menu !!!
# html is untracked on main; populate it from the html-<version> tag on nist-pages so the sdist ships it
# rm -rf html && mkdir html && git archive "html-$(git describe)" | tar -x -C html
# test -f html/index.html || { echo "html missing"; exit 1; }
# cd ~/feasst
# rm -r _skbuild
# rm -r src/feasst.get-info
##python3 -m pip install --upgrade build
# Ensure there is no MANIFEST.in that is messing up files
# Ensure html is up-to-date
#CMAKE_BUILD_PARALLEL_LEVEL=8 python3 -m build --sdist # source-only distribution (or make wheels using cibuildwheel)
##CMAKE_BUILD_PARALLEL_LEVEL=8 CMAKE_ARGS="-DUSE_PYBIND11=ON" python3 -m build
#python3 -m twine check dist/*
#python3 -m pip install --upgrade twine rich
#python3 -m twine upload --repository testpypi dist/*
#
##open a fresh install with wsl
#cmd
#wsl --unregister Ubuntu-26.04 # remove old install
#wsl --install Ubuntu-26.04
#cd
#sudo apt update
#sudo apt upgrade
## test build instructions in documentation, but install from pypi
#CMAKE_BUILD_PARALLEL_LEVEL=8 pip3 install --index-url https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple feasst==0.25.19.4
#feasst
#feasst-menu

