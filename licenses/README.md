# Licences shipped with CloneOne

These are the licence texts CloneOne is required to pass on, and they are
copied into `CloneOne.app/Contents/Resources/licenses` by the application
build. `THIRD_PARTY_NOTICES.md` beside this folder lists every component and
its licence; this folder holds the texts that must travel with the program.

| File | Why it is here |
|---|---|
| `LGPL-3.0.txt` | Qt for Python (PySide6, shiboken6) and the Qt libraries it carries are used under the GNU Lesser General Public Licence version 3. Section 4 of that licence asks that a program conveying the library give prominent notice of its use and include this text. The PySide6 wheels ship no copy of it, so CloneOne supplies one. |
| `GPL-3.0.txt` | The LGPL v3 is written as a set of additional permissions on top of the GNU General Public Licence version 3, and incorporates it by reference; the text is therefore included with it. |

**Relinking Qt.** The LGPL also asks that the person receiving the program be
able to run it with a modified version of the library. `CloneOne.app` is built
in one-folder mode: the Qt libraries are separate files inside
`Contents/Frameworks/PySide6` and `Contents/Frameworks/shiboken6`, and may be
replaced with another build of the same Qt version. Qt's own source is
published at https://download.qt.io/official_releases/qt/ and PySide6's at
https://code.qt.io/cgit/pyside/pyside-setup.git/.

**Primer3 is not here**, because it is not shipped: see `THIRD_PARTY_NOTICES.md`.

- `MIT-seqfold.txt` — the MIT licence of seqfold 0.7.18, whose encoding of the
  Turner and SantaLucia nearest-neighbour tables CloneOne's thermodynamics module
  takes its parameter values from. The code that uses them is CloneOne's own.
