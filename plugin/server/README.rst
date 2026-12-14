*************************************
Server
*************************************

Run FEASST as a server.
Ports are not always closed cleanly.
If a port that did not close properly is reused too soon, the client may return "ConnectionRefusedError: [Errno 111] Connection refused".
Wait a few seconds for the port to clean up, or use a different port.

.. toctree::
   :glob:

   tutorial/tutorial*

FEASST plugin dependencies
============================

* monte_carlo

API
===

.. toctree::
   :maxdepth: 1

   doc/toc
