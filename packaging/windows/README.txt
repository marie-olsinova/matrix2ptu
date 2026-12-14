matrix2ptu - convert Abberior MATRIX .raw / streamed .obf photon streams to PicoQuant PTU
==========================================================================================

Nothing to install: this folder contains its own Python. It can be anywhere
(also a USB stick); it is only read, never changed.

START
  Double-click matrix2ptu_terminal.bat. A terminal opens with the matrix2ptu
  command ready. If Windows says "Windows protected your PC", click
  "More info" and "Run anyway" (the files are not signed).

CONVERT (example for data in D:\Data\2026-11-11)
  Save the .msr together with the .raw / streamed .obf, with the same name.
  matrix2ptu convert D:\Data\2026-11-11\Matrix.raw --validate
      one acquisition; all settings are read from Matrix.msr
  matrix2ptu batch D:\Data\2026-11-11 --validate
      every acquisition in the folder
  Output: D:\Data\2026-11-11\matrix2ptu_out\. Quote paths with spaces:
  matrix2ptu batch "D:\Data\mereni 1"

  Defaults: all parameters from the .msr/.obf; detector-resolved and pooled
  PTU; photons during the scanner flyback left out (--keep-all-photons keeps
  them). Other options: README.md in this folder ("Options you can set").

FROM OTHER SCRIPTS
  Call matrix2ptu.bat with its full path, e.g.
  "C:\matrix2ptu\matrix2ptu-<version>-windows-x64\matrix2ptu.bat" convert D:\Data\Cell1.obf
  Exit code: 0 = ok, 1 = error, 2 = a validation check failed.

PIXEL REASSIGNMENT
  Experimental and disabled by default (correctness not established yet).
  convert never applies it.

Source, updates: https://github.com/marie-olsinova/matrix2ptu/releases
