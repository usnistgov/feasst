***********************************************
Write your own class or plugin
***********************************************

This plugin contains example templates for creating your own custom FEASST Model, Action or Analyze.
Users can make their own class by copy-pasting and renaming a pair of header (.h) and implementation (.cpp) files.
Find an existing class that does something as close as possible to what you want to do, copy and rename it (as detailed below), make some changes and test it.
If it turns out to be useful, you can become a developer/contributor by submitting a pull request on GitHub.

New class
=========

To copy and rename an existing class:

1. Copy and paste this h file, and its corresponding cpp file with a new name. Replace ModelExample with NewName in the cpp and h files, and MODEL_EXAMPLE with NEW_NAME in the h file.

.. code-block:: bash

    cd /path/to/feasst/plugin/example
    sed "s/MODEL_EXAMPLE/NEW_NAME/g" include/model_example.h > include/new_name.h
    sed "s/model_example\.h/new_name.h/g" src/model_example.cpp > src/new_name.cpp
    sed -i "s/ModelExample/NewName/g" include/new_name.h src/new_name.cpp

2. Reinstall FEASST with the "cmake -DEV=ON .." option (clearing build directory recommended for fresh rebuild).

3. (optional) Add C++ tests by performing steps 1 and 2 for /path/to/feasst/plugin/example/test/model_example.cpp . Add tutorials in /path/to/feasst/plugin/example/tutorial .

4. (optional) Change the serialization version found in two places in the cpp
   file from the current 5023 to something else (in both places).

This process can be used on many FEASST classes, not just the ones in the example plugin.
Get started by reading /path/to/feasst/plugin/example/include/model_example.h.

New plugin
==========

Use the example plugin as a template for a new plugin:

1. Copy and rename the entire plugin.

.. code-block:: bash

    cd /path/to/feasst/plugin
    cp -r example new_plugin

2. Remove the classes (.h and .cpp files) that you do not need and make sure the ones you need are renamed to something unique, as described in the previous steps 1-3 for making a new class detailed above.

3. Add one class of new_plugin to the plugin_classes list in /path/to/feasst/dev/tools/depend.py. For example, if there is a class NewName in new_plugin, add the line ``['new_plugin', "NewName"],`` next to the similar lines.

4. Find "set(FEASST_PLUGINS ...)" in /path/to/feasst/CMakeLists.txt and add "new_plugin" to the semicolon-separated list, or use [cmake -DFEASST_PLUGINS="threads;utils;...;new_plugin" ..]

5. Reinstall FEASST with the "cmake -DEV=ON .." option (clearing build directory recommended for fresh rebuild).

.. toctree::
   :glob:

   tutorial/tutorial*

FEASST plugin dependencies
============================

* system

API
===

.. toctree::
   :maxdepth: 1

   doc/toc
