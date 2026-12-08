"""Portable, self-contained demo directories for McUtils and Psience.

Only the authoring methods import McUtils. A copy of this module bootstraps a
distributed demo using the standard library, before either package is installed.
"""

import hashlib
import html
import importlib
import json
import os
from pathlib import Path, PurePosixPath, PureWindowsPath
import re
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request
import zipfile

__all__ = ["Demo", "DemoPortfolio"]

_RESOURCE_DIRECTORY = Path(__file__).with_name("resources")


class Demo:
    """Build a notebook, script, or REPL demo with portable launchers.

    ``cells`` uses NotebookWriter's ``(cell_type, source)`` pairs. Alternatively,
    supply a predefined ``notebook`` or ``script`` file. With none, launch Python.
    ``environment`` is a conda environment mapping or a YAML/JSON file; extra pip
    requirements belong under ``dependencies: [{pip: [...]}]``. ``launcher`` is
    an argv sequence with optional ``{python}`` and ``{target}`` placeholders.
    ``launcher_scripts`` maps output names (``launch.sh``, ``launch.ps1``,
    ``launch.cmd``) to replacement template paths. Omitted scripts use templates
    in Docs/resources; ``@PYTHON@`` expands to the Python version preference.
    ``files`` maps demo-relative destinations to source files or directories to
    copy. Installable local packages must also appear in ``environment``'s pip
    dependencies, using their copied paths relative to the demo directory.
    ``thumbnail`` is an image path relative to the demo directory, or an HTTP(S)
    URL. Include local images through ``files``. If omitted, a file named
    thumbnail.png/svg/webp/jpg/jpeg is discovered in an authored demo directory.
    """

    package_names = {"mcutils": "mccoygroup-mcutils", "psience": "mccoygroup-psience"}
    default_launcher_scripts = {
        "launch.sh": "DemoLaunch.sh",
        "launch.ps1": "DemoLaunch.ps1",
        "launch.cmd": "DemoLaunch.cmd"
    }

    readme_names = ("README.md", "README.rst", "README.txt", "README")
    thumbnail_names = ("thumbnail.png", "thumbnail.svg", "thumbnail.webp", "thumbnail.jpg", "thumbnail.jpeg")

    def __init__(self, name, *, description=None, readout=None, thumbnail=None, cells=None, notebook=None, script=None,
                 environment=None, packages=("mcutils", "psience"),
                 python="3.12", launcher=None, launcher_scripts=None, files=None):
        if sum(x is not None for x in (cells, notebook, script)) > 1:
            raise ValueError("Specify only one of cells, notebook, or script")
        if not re.fullmatch(r"3\.\d+", python) or tuple(map(int, python.split('.'))) < (3, 11):
            raise ValueError("python must be a minor version >=3.11, such as '3.12'")
        self.name = str(name)
        self.description = description
        self.directory = None
        self._readout = os.fspath(readout) if readout is not None else None
        self.thumbnail = thumbnail
        self._archive_file = None
        self.cells = cells
        self.notebook = notebook
        self.script = script
        self.environment = environment
        if isinstance(packages, str):
            packages = (packages,)
        self.packages = tuple(self.package_names.get(p.lower(), p) for p in packages)
        self.python = python
        self.launcher = _launcher(launcher) if launcher is not None else None
        scripts = {} if launcher_scripts is None else dict(launcher_scripts)
        if set(scripts) - self.default_launcher_scripts.keys():
            raise ValueError("launcher_scripts keys must be launch.sh, launch.ps1, or launch.cmd")
        self.launcher_scripts = {name: Path(path).expanduser().absolute() for name, path in scripts.items()}
        self.files = {} if files is None else dict(files)

    @staticmethod
    def _first_paragraph(path):
        """Read prose after Markdown/RST headings, retaining the paragraph's text."""
        text = Path(path).read_text(encoding="utf-8-sig")
        text = re.sub(r"\A---\s*\n.*?\n(?:---|\.\.\.)\s*(?:\n|$)", "", text, count=1, flags=re.S)
        lines = text.splitlines()
        paragraph = []
        i = 0
        while i < len(lines):
            line = lines[i].strip()
            if paragraph:
                if not line or re.match(r"#{1,6}(?:\s|$)", line):break
                paragraph.append(line)
            elif not line or re.match(r"#{1,6}(?:\s|$)", line) or re.fullmatch(r"[=\-~^]{3,}",line):
                pass
            elif line.startswith("<!--"):
                while "-->" not in lines[i] and i + 1 < len(lines):i += 1
            elif i + 1 < len(lines) and re.fullmatch(r"[=\-~^]{3,}\s*", lines[i+1]):
                i += 1
            else:
                paragraph.append(line)
            i += 1
        return " ".join(paragraph)

    def _find_readme(self):
        if self.directory is None:
            companions = {str(name).casefold(): Path(path) for name, path in self.files.items()}
            for name in self.readme_names:
                path = companions.get(name.casefold())
                if path is not None and path.is_file():return path
        roots = [self.directory] if self.directory is not None else [
            Path(path).parent for path in (self.notebook, self.script) if path is not None]
        for directory in roots:
            if not directory.is_dir():continue
            names = {path.name.casefold(): path for path in directory.iterdir() if path.is_file()}
            for name in self.readme_names:
                if name.casefold() in names:return names[name.casefold()]
        return None

    @property
    def description(self):
        """Explicit text, or the first prose paragraph of the demo's README."""
        if self._description is not None:return self._description
        readme = self._find_readme()
        return "" if readme is None else self._first_paragraph(readme)

    @description.setter
    def description(self, value):
        if value is not None and not isinstance(value, str):raise TypeError("description must be text or None")
        self._description = value

    @property
    def readout(self):
        """The explicit readout, or a sibling readouts/<demo folder>.html file."""
        if self._readout is not None:
            if urllib.parse.urlparse(self._readout).scheme in {"http", "https"}:return self._readout
            path = Path(self._readout)
            return path if path.is_absolute() or self.directory is None else self.directory / path
        if self.directory is not None:
            for path in [self.directory.parent / "readouts" / (self.directory.name + ".html"),
                         self.directory / "readout.html"]:
                if path.is_file():return path
        return None

    @classmethod
    def from_directory(cls, directory, **overrides):
        """Load an authored demo without importing or executing its notebook/script."""
        directory = Path(directory).resolve()
        config = json.loads((directory / "demo.json").read_text(encoding="utf-8"))
        if config.get("format") != 1:raise ValueError("Unsupported demo format in " + str(directory / "demo.json"))
        target = config.get("target")
        source = None
        if target is not None:
            relative = PurePosixPath(str(target).replace("\\", "/"))
            if relative.is_absolute() or PureWindowsPath(str(target)).drive or ".." in relative.parts:
                raise ValueError("Demo targets must remain inside their folder")
            source = directory.joinpath(*relative.parts)
            if not source.resolve().is_relative_to(directory) or not source.is_file():
                raise ValueError("Missing or external demo target: " + str(source))
        generated = {"demo.json", "environment.yml", ".demo.py", "demo.zip", *cls.default_launcher_scripts}
        if target is not None:generated.add(PurePosixPath(str(target)).parts[0])
        files = {path.name:path for path in directory.iterdir()
                 if path.name not in generated | {".demo", ".git", "__pycache__", ".ipynb_checkpoints", ".DS_Store"}}
        options = dict(description=config.get("description"), readout=config.get("readout"), thumbnail=config.get("thumbnail"),
                       notebook=source if config.get("notebook") else None,
                       script=source if source is not None and not config.get("notebook") else None,
                       environment=directory / "environment.yml", packages=(),
                       python=config.get("python", "3.12"), launcher=config.get("launcher"),
                       launcher_scripts={name:directory/name for name in cls.default_launcher_scripts if (directory/name).is_file()},
                       files=files)
        options.update(overrides)
        demo = cls(config.get("name", directory.name), **options)
        demo.directory = directory
        return demo

    @property
    def thumbnail(self):
        """Explicit image reference, or thumbnail.* in the authored demo folder."""
        if self._thumbnail is not None:
            if urllib.parse.urlparse(self._thumbnail).scheme in {"http", "https"}:return self._thumbnail
            path = Path(self._thumbnail)
            return path if self.directory is None else self.directory / path
        if self.directory is not None:
            for name in self.thumbnail_names:
                path = self.directory / name
                if path.is_file():return path
        return None

    @thumbnail.setter
    def thumbnail(self, value):
        if value is not None:
            value = os.fspath(value)
            if not isinstance(value, str):raise TypeError("thumbnail must be a path, URL, or None")
            url = urllib.parse.urlparse(value)
            if url.scheme in {"http", "https"} and url.netloc:
                pass
            else:
                path = PurePosixPath(value.replace("\\", "/"))
                if (url.scheme or url.netloc or not value or path.is_absolute()
                        or PureWindowsPath(value).drive or not path.parts or ".." in path.parts):
                    raise ValueError("thumbnail must be a demo-relative image path or an HTTP(S) URL")
                value = path.as_posix()
        self._thumbnail = value

    def archive(self, target=None, *, overwrite=False):
        """ZIP a written/loaded demo, including its hidden bootstrap but excluding environments."""
        if self.directory is None:raise ValueError("Write or load the demo before archiving it")
        directory = self.directory.resolve()
        target = directory / "demo.zip" if target is None else Path(target).absolute()
        if target.exists() and not overwrite:raise FileExistsError(target)
        if target.is_symlink():raise ValueError("Archive output must not be a symbolic link")
        excluded = {".demo", ".git", "__pycache__", ".ipynb_checkpoints", ".DS_Store"}
        files = []
        excluded_outputs = {target.resolve(), (directory / "demo.zip").resolve()}
        for root, dirs, names in os.walk(directory):
            root = Path(root)
            dirs[:] = sorted(name for name in dirs if name not in excluded)
            for name in [*dirs, *sorted(names)]:
                path = root / name
                if name in excluded or path.suffix == ".pyc" or path.resolve() in excluded_outputs:continue
                if path.is_symlink():raise ValueError("Demo archives must contain real files: " + str(path))
                if path.is_file():files.append(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as archive:
            for path in files:archive.write(path, directory.name + "/" + path.relative_to(directory).as_posix())
        self._archive_file = target
        return target

    def _file_copies(self, directory, generated):
        """Validate the complete copy plan before writing any authored files."""
        reserved = {name.casefold() for name in generated}
        reserved.update({".demo", "demo.py", "demo.ipynb", *self.default_launcher_scripts})
        copies = []
        outputs = []
        destinations = []
        for name, source in self.files.items():
            name = os.fspath(name)
            relative = PurePosixPath(name.replace("\\", "/"))
            if (relative.is_absolute() or PureWindowsPath(name).drive or not relative.parts
                    or ".." in relative.parts or any(":" in part for part in relative.parts)):
                raise ValueError("Companion destinations must be relative paths inside the demo: " + name)
            parts = tuple(part.casefold() for part in relative.parts)
            if parts[0] in reserved:
                raise ValueError("Companion destination conflicts with a generated demo file: " + name)
            if any(parts[:len(other)] == other or other[:len(parts)] == parts for other in destinations):
                raise ValueError("Companion destinations overlap: " + name)
            destinations.append(parts)
            source = Path(source).expanduser().resolve(strict=True)
            if not source.is_file() and not source.is_dir():
                raise ValueError("Companion sources must be files or directories: " + str(source))
            if source.is_dir():
                if directory.resolve().is_relative_to(source):
                    raise ValueError("The output directory cannot be inside a companion source directory")
                # A portable bundle contains actual files rather than links to
                # paths that may not exist on the recipient's machine.
                members = list(source.rglob("*"))
                if any(item.is_symlink() for item in members):
                    raise ValueError("Companion directories must not contain symbolic links: " + str(source))
            target = directory.joinpath(*relative.parts)
            copies.append((source, target))
            outputs.append(target)
            if source.is_dir():
                outputs.extend(target / item.relative_to(source) for item in members)
        for target in [*(directory / name for name in generated), *outputs]:
            if not target.resolve().is_relative_to(directory.resolve()):
                raise ValueError("Output path resolves outside the demo directory: " + str(target))
            if target.is_symlink():
                raise ValueError("Output paths must not be symbolic links: " + str(target))
            for parent in target.parents:
                if parent == directory:
                    break
                if parent.is_symlink() or parent.exists() and not parent.is_dir():
                    raise ValueError("Output parent must be an ordinary directory: " + str(parent))
        return copies

    def _environment(self, notebook):
        if self.environment is None:
            data = {}
        elif isinstance(self.environment, dict):
            data = self.environment
        else:
            text = Path(self.environment).read_text(encoding="utf-8")
            try:
                data = json.loads(text)
            except ValueError:
                # Existing optional YAML backend; no handwritten YAML parser.
                from ..Scaffolding import YAMLSerializer
                data = YAMLSerializer().api.safe_load(text)
        data = json.loads(json.dumps(data))  # copy caller-owned nested containers
        if not isinstance(data, dict):
            raise ValueError("environment must be a mapping")
        data.setdefault("name", re.sub(r"[^a-zA-Z0-9_-]", "-", self.name) or "demo")
        data.setdefault("channels", ["conda-forge"])
        deps = data.setdefault("dependencies", [])
        if not isinstance(deps, list):
            raise ValueError("environment dependencies must be a list")
        if not any(isinstance(d, str) and re.match(r"^python(?:\s|[<>=!]|$)", d) for d in deps):
            deps.insert(0, "python=" + self.python)
        if "pip" not in deps:
            deps.append("pip")
        pip = next((d["pip"] for d in deps if isinstance(d, dict) and "pip" in d), None)
        if pip is None:
            pip = []
            deps.append({"pip": pip})
        required = [*self.packages, "PyYAML", "packaging"]
        if notebook:
            required += ["jupyterlab", "ipykernel"]
        if not isinstance(pip, list):
            raise ValueError("environment pip dependencies must be a list")
        # A user's versioned declaration wins over an unversioned default.
        declared = {_requirement_name(r) for r in pip}
        for requirement in required:
            if _requirement_name(requirement) not in declared:
                pip.append(requirement)
        _environment_parts(data)
        return data

    def write(self, directory, *, platforms=("posix", "windows"), overwrite=False):
        """Write demo files; do not create an environment or install anything.

        Both OS launchers are emitted by default. Existing authored files are
        protected unless ``overwrite=True`` is explicitly supplied.
        """
        platforms = tuple(platforms)
        if set(platforms) - {"posix", "windows"}:
            raise ValueError("platforms must contain 'posix' and/or 'windows'")
        directory = Path(directory).absolute()
        target = None
        kernel = "python3"
        files = {}
        if self.cells is not None:
            from ..Jupyter import NotebookWriter
            target = "demo.ipynb"
            files[target] = json.dumps(NotebookWriter(self.cells).to_json(), indent=1)
        elif self.notebook is not None or self.script is not None:
            source = Path(self.notebook if self.notebook is not None else self.script)
            target = "demo.ipynb" if self.notebook is not None else "demo.py"
            files[target] = source.read_text(encoding="utf-8")
            if self.notebook is not None:
                document = json.loads(files[target])
                if document.get("nbformat") != 4 or not isinstance(document.get("cells"), list):
                    raise ValueError("Predefined notebook must be a v4 notebook")
                kernelspec = document.get("metadata", {}).get("kernelspec", {})
                if kernelspec.get("language", "python").lower() != "python":
                    raise ValueError("Demo notebooks must use a Python kernel")
                kernel = kernelspec.get("name", "python3")
                if not isinstance(kernel, str) or not re.fullmatch(r"[a-zA-Z0-9._-]+", kernel):
                    raise ValueError("Notebook kernel name must contain only letters, digits, '.', '_', or '-'")
        notebook = target is not None and target.endswith(".ipynb")
        launch = self.launcher
        if launch is None:
            launch = (["{python}", "-m", "jupyterlab", "{target}"] if notebook else
                      ["{python}", "-i", "{target}"] if target else ["{python}", "-i"])
        config = {
            "format": 1, "name": self.name, "python": self.python,
            "target": target, "notebook": notebook, "kernel": kernel, "launcher": launch
        }
        if self._description is not None:config["description"] = self._description
        if self._readout is not None:config["readout"] = self._readout
        if self._thumbnail is not None:config["thumbnail"] = self._thumbnail
        files["demo.json"] = json.dumps(config, indent=2) + "\n"
        # JSON is valid YAML. This keeps generated demos independent of a YAML
        # installation until a user chooses to edit this as conventional YAML.
        files["environment.yml"] = json.dumps(self._environment(notebook), indent=2) + "\n"
        files[".demo.py"] = Path(__file__).read_text(encoding="utf-8")
        scripts = []
        if "posix" in platforms:
            scripts.append("launch.sh")
        if "windows" in platforms:
            scripts.extend(("launch.ps1", "launch.cmd"))
        for name in scripts:
            template = self.launcher_scripts.get(name)
            if template is None:
                template = _RESOURCE_DIRECTORY / self.default_launcher_scripts[name]
            files[name] = template.read_text(encoding="utf-8").replace("@PYTHON@", self.python)
        copies = self._file_copies(directory, files)
        conflicts = [directory / name for name in files if (directory / name).exists()]
        conflicts.extend(target for _, target in copies if target.exists())
        if conflicts and not overwrite:
            raise FileExistsError("Demo files already exist: " + ", ".join(map(str, conflicts)))
        for source, target in copies:
            if target.exists() and source.is_dir() != target.is_dir():
                raise ValueError("Companion source and destination types differ: " + str(target))
        directory.mkdir(parents=True, exist_ok=True)
        for name, content in files.items():
            path = directory / name
            path.write_text(content, encoding="utf-8", newline="")
            if name == "launch.sh":
                path.chmod(path.stat().st_mode | 0o111)
        for source, target in copies:
            if source == target.resolve():
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            if source.is_dir():
                shutil.copytree(source, target, dirs_exist_ok=overwrite)
            else:
                shutil.copy2(source, target)
        self.directory = directory
        return directory


class DemoPortfolio:
    """Build a static index and ZIP downloads from a folder of authored demos.

    Uses the same ResourceLocator/TemplateEngine conventions as Docs. Custom
    template directories take precedence over the bundled demo_index.html and
    demo_card.html files; either template can also be supplied as a file path.
    No notebook/script is executed and no environment is prepared.
    """

    def __init__(self, directory, demos=None, *, title=None, description="", recursive=False,
                 templates_directory=None, index_template="demo_index.html", card_template="demo_card.html",
                 downloads_directory="downloads", **template_parameters):
        self.directory = Path(directory).absolute()
        self._demos = None if demos is None else [d if isinstance(d, Demo) else Demo.from_directory(d) for d in demos]
        self.title = self.directory.name if title is None else str(title)
        self.description = description
        self.recursive = recursive
        self.templates_directory = templates_directory
        self.index_template = index_template
        self.card_template = card_template
        self.downloads_directory = downloads_directory
        self.template_parameters = template_parameters

    def discover(self):
        """Find demo.json markers, stopping at demo roots and skipping generated environments."""
        if not self.directory.is_dir():raise NotADirectoryError(self.directory)
        found = []
        for root, dirs, files in os.walk(self.directory):
            root = Path(root)
            dirs[:] = sorted(d for d in dirs if d not in {".demo", ".git", "__pycache__", ".ipynb_checkpoints", "downloads"}
                             and not (root/d).is_symlink())
            if "demo.json" in files:
                found.append(Demo.from_directory(root))
                dirs[:] = []
            elif not self.recursive and root != self.directory:
                dirs[:] = []
        return found

    @property
    def demos(self):
        if self._demos is None:self._demos = self.discover()
        return self._demos

    def get_template_engine(self):
        from ..Formatters import ResourceLocator, TemplateEngine
        custom = self.templates_directory
        if isinstance(custom, ResourceLocator):locator = custom
        else:
            custom = [] if custom is None else [custom] if isinstance(custom, (str, os.PathLike)) else list(custom)
            locator = ResourceLocator([[*(os.fspath(path) for path in custom), str(_RESOURCE_DIRECTORY / "templates")]])
        return TemplateEngine(locator)

    @staticmethod
    def _url(path, directory):
        if isinstance(path, str) and urllib.parse.urlparse(path).scheme in {"http", "https"}:return path
        return urllib.parse.quote(Path(os.path.relpath(Path(path).resolve(), Path(directory).resolve())).as_posix(), safe="/.-_~")

    def _archive_target(self, demo):
        if self.downloads_directory is None:return demo._archive_file or demo.directory / "demo.zip"
        directory = Path(self.downloads_directory)
        if not directory.is_absolute():directory = self.directory / directory
        try:relative = demo.directory.resolve().relative_to(self.directory.resolve())
        except ValueError:relative = Path(demo.directory.name)
        return directory / relative / "demo.zip"

    def get_demo_parameters(self, demo, target, index):
        from ..Jupyter import JHTML
        directory = target.parent
        readout = demo.readout
        if isinstance(readout, Path) and not readout.is_file():readout = None
        source = demo.notebook or demo.script
        url = self._url(readout, directory) if readout is not None else self._url(source, directory) if source else ""
        archive = demo._archive_file or self._archive_target(demo)
        download_url = self._url(archive, directory) if archive.is_file() else ""
        primary = JHTML.Anchor("View readout" if readout is not None else "Notebook file" if demo.notebook else "Script file",
                              href=url, cls="button primary").tostring() if url else ""
        download = JHTML.Anchor("Download demo.zip", href=download_url, download="demo.zip", cls="button secondary").tostring() if download_url else ""
        thumbnail = demo.thumbnail
        if isinstance(thumbnail, Path) and not thumbnail.is_file():raise FileNotFoundError(thumbnail)
        thumbnail_url = self._url(thumbnail, directory) if thumbnail is not None else ""
        thumbnail_html = ""
        if thumbnail_url:
            image = JHTML.Image(src=thumbnail_url, alt=demo.name, loading="lazy", decoding="async",
                                cls="demo-thumbnail")
            thumbnail_html = (JHTML.Anchor(image, href=url, cls="demo-thumbnail-link").tostring()
                              if url else image.tostring())
        return dict(id="demo-"+str(index), name=html.escape(demo.name), description=html.escape(demo.description),
                    name_link=JHTML.Anchor(demo.name, href=url).tostring() if url else html.escape(demo.name),
                    url=html.escape(url, quote=True), readout_url=html.escape(self._url(readout,directory),quote=True) if readout is not None else "",
                    download_url=html.escape(download_url,quote=True), primary_link=primary, download_link=download,
                    python=demo.python, kind="Notebook" if demo.notebook else "Script" if demo.script else "Interactive Python",
                    thumbnail_url=html.escape(thumbnail_url, quote=True), thumbnail_html=thumbnail_html,
                    thumbnail_alt=html.escape(demo.name, quote=True), demo=demo)

    def _render(self, engine, template, parameters):
        path = Path(template)
        if path.is_file():template = path.read_text(encoding="utf-8")
        elif path.is_absolute():raise FileNotFoundError(path)
        elif engine.locator.locate(os.fspath(template)) is None:raise FileNotFoundError(template)
        return engine.format(os.fspath(template), **parameters)

    def build(self, target=None, *, create_archives=True, overwrite=True):
        """Write an index; relative targets are resolved inside the portfolio directory."""
        target = self.directory / "index.html" if target is None else Path(target)
        if not target.is_absolute():target = self.directory / target
        if target.exists() and not overwrite:raise FileExistsError(target)
        demos = self.demos
        if any(demo.directory is None for demo in demos):raise ValueError("Portfolio demos must be written or loaded first")
        archive_targets = [self._archive_target(demo).resolve() for demo in demos]
        if len(set(archive_targets)) != len(archive_targets):raise ValueError("Demo download paths collide")
        engine = self.get_template_engine()
        # Validate templates before creating output archives.
        for template in [self.index_template, self.card_template]:
            if not Path(template).is_file() and engine.locator.locate(os.fspath(template)) is None:raise FileNotFoundError(template)
        for demo in demos:
            thumbnail = demo.thumbnail
            if isinstance(thumbnail, Path) and not thumbnail.is_file():raise FileNotFoundError(thumbnail)
        if create_archives:
            for demo, archive in zip(demos,archive_targets):demo.archive(archive,overwrite=overwrite)
        rows = [self.get_demo_parameters(demo,target,index) for index,demo in enumerate(demos)]
        cards = "\n".join(self._render(engine,self.card_template,row) for row in rows)
        parameters = dict(self.template_parameters, title=html.escape(self.title),
                          description=html.escape(self.description or ""), demo_count=len(demos), demos=rows, cards=cards,
                          empty_message="No demos found in this folder." if not demos else "")
        text = self._render(engine,self.index_template,parameters)
        target.parent.mkdir(parents=True,exist_ok=True)
        target.write_text(text,encoding="utf-8")
        return target


def _requirement_name(requirement):
    if not isinstance(requirement, str) or not requirement.strip():
        raise ValueError("pip requirements must be nonempty strings")
    return re.sub(r"[-_.]+", "-", re.split(r"[\[\s<>=!~@;]", requirement.strip(), 1)[0]).lower()


def _launcher(value):
    if isinstance(value, str):
        value = json.loads(value)
    if not isinstance(value, (list, tuple)) or not value or not all(isinstance(a, str) for a in value):
        raise ValueError("launcher must be a nonempty argv array (or its JSON representation)")
    return list(value)


def _environment_parts(data):
    if not isinstance(data, dict) or set(data) - {"name", "channels", "dependencies", "variables"}:
        raise ValueError("Supported environment.yml fields: name, channels, dependencies, variables")
    if not isinstance(data.get("channels", []), list) or not all(isinstance(c, str) for c in data.get("channels", [])):
        raise ValueError("channels must be a list of strings")
    variables = data.get("variables", {})
    if not isinstance(variables, dict) or not all(isinstance(k, str) and isinstance(v, (str, int, float)) for k, v in variables.items()):
        raise ValueError("variables must map names to strings or numbers")
    deps = data.get("dependencies", [])
    if not isinstance(deps, list):
        raise ValueError("dependencies must be a list")
    python, conda, pip = None, [], []
    for dep in deps:
        if isinstance(dep, str):
            if re.match(r"^python(?:\s|[<>=!]|$)", dep):
                if python is not None:
                    raise ValueError("Only one Python dependency is supported")
                python = dep[len("python"):].strip() or ">=3.11"
            elif dep != "pip":
                conda.append(dep)
        elif isinstance(dep, dict) and set(dep) == {"pip"} and isinstance(dep["pip"], list):
            for req in dep["pip"]:
                _requirement_name(req)
            pip.extend(dep["pip"])
        else:
            raise ValueError("Dependencies must be conda strings or {'pip': [requirements]}")
    return python or ">=3.11", conda, pip


def _run(argv, **kwargs):
    print("[demo] " + subprocess.list2cmdline(list(map(str, argv))), flush=True)
    return subprocess.run(list(map(str, argv)), check=True, **kwargs)


def _vendor(root, package, module):
    """Install bootstrap-only helpers locally, never into the host interpreter."""
    vendor = root / ".demo" / "vendor"
    sys.path.insert(0, str(vendor))
    try:
        return __import__(module, fromlist=["*"])
    except ImportError:
        uv = shutil.which("uv")
        if not uv:
            local_uv = root / ".demo" / "tools" / ("uv.exe" if os.name == "nt" else "uv")
            if local_uv.is_file():
                uv = str(local_uv)
        if uv:
            command = [uv, "pip", "install", "--python", sys.executable]
        elif subprocess.run([sys.executable, "-m", "pip", "--version"], capture_output=True).returncode == 0:
            command = [sys.executable, "-m", "pip", "install"]
        else:
            # A host Python without pip must not be modified with ensurepip.
            bootstrap = root / ".demo" / "bootstrap-helpers"
            try:
                _run([sys.executable, "-m", "venv", bootstrap], cwd=root)
                command = [_env_python(bootstrap), "-m", "pip", "install"]
            except (OSError, subprocess.CalledProcessError):
                uv = _install_uv(root)
                command = [uv, "pip", "install", "--python", sys.executable]
        _run([*command, "--target", vendor, package], cwd=root)
        importlib.invalidate_caches()
        return __import__(module, fromlist=["*"])


def _python_spec(constraint):
    # Conda's single '=' means a version prefix; packaging uses '==x.y.*'.
    if constraint.startswith("=") and not constraint.startswith("=="):
        version = constraint[1:]
        return "==" + version + (".*" if "*" not in version else "")
    return constraint


def _version(python):
    result = subprocess.run([str(python), "-c", "import sys; print('.'.join(map(str, sys.version_info[:3])))"],
                            capture_output=True, text=True, check=True)
    return result.stdout.strip()


def _env_python(prefix):
    if os.name == "nt":
        # Conda uses <prefix>/python.exe; venv uses Scripts/python.exe.
        return prefix / ("python.exe" if (prefix / "python.exe").is_file() else "Scripts/python.exe")
    return prefix / "bin/python"


def _install_uv(root):
    """Use the official installer and confine its installation to the demo."""
    dest = root / ".demo" / "tools"
    dest.mkdir(parents=True, exist_ok=True)
    windows = os.name == "nt"
    installer = dest / ("uv-install.ps1" if windows else "uv-install.sh")
    urllib.request.urlretrieve("https://astral.sh/uv/install." + ("ps1" if windows else "sh"), installer)
    env = dict(os.environ, UV_UNMANAGED_INSTALL=str(dest))
    command = (["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", installer] if windows else
               ["sh", installer])
    _run(command, env=env)
    executable = dest / ("uv.exe" if windows else "uv")
    if not executable.is_file():
        raise RuntimeError("uv installer did not produce " + str(executable))
    return str(executable)


def _local_environment(root, data):
    """Resolve local pip paths and fingerprint their installable contents.

    The public environment.yml stays portable; native managers receive a local
    resolved copy so their own workspace location cannot change relative paths.
    """
    prepared = json.loads(json.dumps(data))
    api = _vendor(root, "packaging", "packaging.requirements")
    local = set()
    for dependency in prepared.get("dependencies", []):
        if not isinstance(dependency, dict) or "pip" not in dependency:
            continue
        for index, requirement in enumerate(dependency["pip"]):
            editable = ""
            text = requirement.strip()
            if text.startswith(("-e ", "--editable ")):
                editable, text = text.split(None, 1)
                editable += " "
            try:
                parsed = api.Requirement(text)
            except api.InvalidRequirement:
                parsed = None
            if parsed is not None and parsed.marker is not None and not parsed.marker.evaluate():
                continue
            local_url = parsed.url if parsed is not None else text if text.startswith("file:") else None
            fragment = ""
            if local_url is not None:
                url = urllib.parse.urlsplit(local_url)
                if url.scheme != "file":
                    continue
                if url.netloc not in ("", "localhost"):
                    raise ValueError("Local package URLs must refer to this machine")
                path = Path(urllib.request.url2pathname(url.path))
                extras = ""
                fragment = "#" + url.fragment if url.fragment else ""
            else:
                match = re.fullmatch(r"(.+?)(\[[^\]]+\])?", text)
                path_text, extras = match.groups()
                path = Path(path_text).expanduser()
                explicit = path_text.startswith(("./", "../", "/", "\\")) or PureWindowsPath(path_text).drive
                archive = path_text.endswith((".whl", ".zip", ".tar.gz", ".tar.bz2", ".tgz"))
                if not explicit and not archive and (parsed is not None or not (root / path).exists()):
                    continue
                parsed = None
            if not path.is_absolute():
                path = root / path
            path = path.resolve(strict=True)
            if not path.is_file() and not path.is_dir():
                raise ValueError("Local package must be a file or directory: " + str(path))
            local.add(path)
            if parsed is None:
                resolved = path.as_uri() + (extras or "") + fragment
            else:
                parsed.url = path.as_uri() + fragment
                resolved = str(parsed)
            dependency["pip"][index] = editable + resolved
    digest = hashlib.sha256()
    for path in sorted(local):
        digest.update(str(path).encode())
        if path.is_file():
            files = [path]
        else:
            files = []
            for current, directories, names in os.walk(path):
                directories[:] = sorted(d for d in directories
                                        if d not in (".git", ".demo", "__pycache__")
                                        and not d.endswith(".egg-info")
                                        and not (Path(current) == path and d in ("build", "dist")))
                files.extend(Path(current) / name for name in sorted(names)
                             if not name.endswith((".pyc", ".pyo")))
        for file in files:
            digest.update(b"\0" + str(file.relative_to(path) if path.is_dir() else file.name).encode() + b"\0")
            with file.open("rb") as stream:
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(chunk)
    return prepared, digest.hexdigest()


def _git_pins(root, requirements):
    """Find named Git dependencies pinned to a complete immutable commit ID."""
    api = _vendor(root, "packaging", "packaging.requirements")
    pins = []
    for requirement in requirements:
        try:
            parsed = api.Requirement(requirement)
        except api.InvalidRequirement:
            continue
        if parsed.url is None or not parsed.url.startswith("git+"):
            continue
        url = urllib.parse.urlsplit(parsed.url[4:])
        path, separator, revision = url.path.rpartition("@")
        if not separator or not re.fullmatch(r"[0-9a-fA-F]{40}|[0-9a-fA-F]{64}", revision):
            continue
        pins.append({
            "name": parsed.name,
            "url": urllib.parse.urlunsplit((url.scheme, url.netloc, path.rstrip("/"), url.query, "")),
            "commit": revision.lower(),
            "subdirectory": urllib.parse.parse_qs(url.fragment).get("subdirectory", [""])[0].strip("/"),
            "marker": str(parsed.marker) if parsed.marker is not None else None,
            "requirement": requirement
        })
    return pins


def _commit_mismatches(pins):
    """Inspect this interpreter's installed PEP 610 provenance without imports."""
    import importlib.metadata as metadata

    def origin(url):
        # PEP 610 redacts credentials, and installers may decode file URLs.
        if not isinstance(url, str):
            return None
        parsed = urllib.parse.urlsplit(url.removeprefix("git+"))
        return (parsed.scheme.lower(), parsed.netloc.rsplit("@", 1)[-1].lower(),
                urllib.parse.unquote(parsed.path).rstrip("/"), parsed.query)

    mismatches = []
    for pin in pins:
        if pin["marker"] is not None:
            from packaging.markers import Marker
            if not Marker(pin["marker"]).evaluate():
                continue
        try:
            distribution = metadata.distribution(pin["name"])
            source = json.loads(distribution.read_text("direct_url.json") or "{}")
        except (metadata.PackageNotFoundError, ValueError):
            source = {}
        vcs = source.get("vcs_info", {})
        if (vcs.get("vcs") != "git" or vcs.get("commit_id", "").lower() != pin["commit"]
                or origin(source.get("url", "")) != origin(pin["url"])
                or source.get("subdirectory", "").strip("/") != pin["subdirectory"]):
            mismatches.append(pin["name"])
    return mismatches


def _check_commits(root, python, pins):
    if not pins:
        return []
    # Load the standalone helper in the target interpreter. Distribution metadata
    # is sufficient; importing McUtils/Psience would load scientific dependencies.
    code = ("import importlib.util,json,sys; "
            "s=importlib.util.spec_from_file_location('demo_bootstrap',sys.argv[1]); "
            "m=importlib.util.module_from_spec(s); s.loader.exec_module(m); "
            "print(json.dumps(m._commit_mismatches(json.loads(sys.argv[2]))))")
    result = subprocess.run([str(python), "-c", code, str(root / ".demo.py"), json.dumps(pins)],
                            capture_output=True, text=True, check=True)
    return json.loads(result.stdout)


def _prepare(root, config, data, manager, existing=None):
    _environment_parts(data)
    prepared, local_digest = _local_environment(root, data)
    constraint, conda, requirements = _environment_parts(prepared)
    pins = _git_pins(root, requirements)
    specifiers = _vendor(root, "packaging", "packaging.specifiers")
    accepted = specifiers.SpecifierSet(_python_spec(constraint) + ",>=3.11")
    digest = hashlib.sha256((json.dumps(prepared, sort_keys=True) + "\nlocal=" + local_digest + "\nformat=1\nnotebook="
                             + str(config["notebook"]) + "\nkernel="
                             + config.get("kernel", "python3")).encode()).hexdigest()[:16]
    state = root / ".demo"
    state.mkdir(exist_ok=True)
    req_file = state / "requirements.txt"
    req_file.write_text("\n".join(requirements) + "\n", encoding="utf-8")
    pin_file = state / "pinned-requirements.txt"
    pin_file.write_text("\n".join(pin["requirement"] for pin in pins) + "\n", encoding="utf-8")
    environment_file = state / "resolved-environment.yml"
    environment_file.write_text(json.dumps(prepared, indent=2) + "\n", encoding="utf-8")
    errors = []
    uv = shutil.which("uv")
    if uv is None:
        local_uv = state / "tools" / ("uv.exe" if os.name == "nt" else "uv")
        if local_uv.is_file():
            uv = str(local_uv)

    def valid(python):
        return python.is_file() and _version(python) in accepted

    def install(prefix, provider, tool=None, wrapper=()):
        python = _env_python(prefix)
        if not valid(python):
            raise RuntimeError("Environment Python does not satisfy " + str(accepted))
        marker = prefix / (".mcutils-demo-" + digest)
        # Fresh environments may not have the marker evaluator installed yet.
        mismatches = _check_commits(root, python, pins) if marker.is_file() else []
        if not marker.is_file() or mismatches:
            cmd = ([uv, "pip", "install", "--python", python] if uv and provider in ("uv", "existing") else
                   [*wrapper, python, "-m", "pip", "install"])
            if requirements and provider != "pixi":
                _run([*cmd, "-r", req_file], cwd=root)
            mismatches = _check_commits(root, python, pins)
            if mismatches and provider != "pixi":
                # Different commits may publish the same package version.
                # Reinstall just the explicitly pinned projects, then resolve
                # their dependencies again against the complete declaration.
                force = "--reinstall" if uv and provider in ("uv", "existing") else "--force-reinstall"
                _run([*cmd, force, "--no-deps", "-r", pin_file], cwd=root)
                _run([*cmd, "-r", req_file], cwd=root)
                mismatches = _check_commits(root, python, pins)
            if mismatches:
                raise RuntimeError("Installed Git commits do not match the declared pins: " + ", ".join(mismatches))
            if config["notebook"]:
                # Predefined notebooks may name a different Python kernel.
                # Register that exact name inside this environment.
                _run([*wrapper, python, "-m", "ipykernel", "install", "--prefix", prefix,
                      "--name", config.get("kernel", "python3"),
                      "--display-name", "Python (" + config["name"] + ")"], cwd=root)
            marker.touch()
        return python, list(wrapper), prefix

    if existing is not None:
        prefix = Path(existing).expanduser().absolute()
        if not prefix.is_dir() or not valid(_env_python(prefix)):
            raise RuntimeError("DEMO_ENV must be an existing environment satisfying " + str(accepted))
        wrapper = []
        if (prefix / "conda-meta").is_dir():
            tool = shutil.which("conda")
            if not tool:
                raise RuntimeError("Reusing a conda environment requires conda on PATH")
            wrapper = [tool, "run", "--no-capture-output", "--prefix", str(prefix)]
            if conda and not (prefix / (".mcutils-demo-" + digest)).exists():
                _run([tool, "env", "update", "--prefix", prefix, "--file", environment_file], cwd=root)
        elif conda:
            raise RuntimeError("Conda dependencies require an existing conda environment or Pixi/Conda creation")
        return install(prefix, "existing", wrapper=wrapper)

    def attempt(provider, tool=None):
        if conda and provider in ("uv", "venv"):
            raise RuntimeError("environment.yml has conda dependencies; use pixi or conda")
        prefix = state / "envs" / (provider + "-" + digest)
        if provider == "pixi":
            project = state / "pixi" / digest
            manifest = project / "pixi.toml"
            if not manifest.exists():
                project.mkdir(parents=True, exist_ok=True)
                _run([tool, "init", "--import", environment_file, project], cwd=root)
            _run([tool, "install", "--manifest-path", manifest], cwd=root)
            prefix = project / ".pixi" / "envs" / "default"
            wrapper = [tool, "run", "--manifest-path", str(manifest), "--"]
            return install(prefix, provider, wrapper=wrapper)
        if not _env_python(prefix).exists():
            prefix.parent.mkdir(parents=True, exist_ok=True)
            if provider == "uv":
                # uv's automatic discovery can omit an interpreter inside an
                # existing venv. Reuse the bootstrap Python when it fits.
                request = sys.executable if _version(sys.executable) in accepted else str(accepted)
                _run([tool, "venv", "--python", request, prefix], cwd=root)
            elif provider == "conda":
                _run([tool, "env", "create", "--yes", "--prefix", prefix, "--file", environment_file], cwd=root)
            else:
                candidates = [sys.executable, "python" + config["python"], "python3", "python"]
                candidates += ["python3." + str(minor) for minor in range(20, 10, -1)]
                for candidate in dict.fromkeys(candidates):
                    interpreter = shutil.which(candidate)
                    if not interpreter:
                        continue
                    try:
                        if _version(interpreter) not in accepted:
                            continue
                        _run([interpreter, "-m", "venv", prefix], cwd=root)
                        break
                    except (OSError, subprocess.CalledProcessError):
                        continue
                else:
                    raise RuntimeError("No usable Python/venv satisfies " + str(accepted))
        wrapper = ([tool, "run", "--no-capture-output", "--prefix", str(prefix)] if provider == "conda" else [])
        return install(prefix, provider, wrapper=wrapper)

    providers = ("uv", "pixi", "venv", "conda") if manager == "auto" else (manager,)
    for provider in providers:
        tool = uv if provider == "uv" else shutil.which(provider) if provider != "venv" else None
        if provider != "venv" and not tool:
            errors.append(provider + ": unavailable")
            continue
        try:
            return attempt(provider, tool)
        except (OSError, RuntimeError, subprocess.CalledProcessError) as exc:
            errors.append(provider + ": " + str(exc))
            print("[demo] " + errors[-1], file=sys.stderr)
    if manager == "auto" and not conda:
        # This also repairs a broken existing uv installation after all other
        # environment builders have been tried.
        try:
            uv = _install_uv(root)
            return attempt("uv", uv)
        except (OSError, RuntimeError, subprocess.CalledProcessError) as exc:
            errors.append("uv bootstrap: " + str(exc))
    raise RuntimeError("Could not prepare the demo environment:\n" + "\n".join(errors))


def _launch(arguments=()):
    """Entry point used by the generated scripts; arguments pass through as-is."""
    manager = os.environ.get("DEMO_MANAGER", "auto")
    existing = os.environ.get("DEMO_ENV")
    launcher = os.environ.get("DEMO_LAUNCHER")
    if manager not in ("auto", "uv", "pixi", "venv", "conda"):
        raise ValueError("DEMO_MANAGER must be auto, uv, pixi, venv, or conda")
    root = Path(__file__).resolve().parent
    config = json.loads((root / "demo.json").read_text(encoding="utf-8"))
    if config.get("format") != 1:
        raise ValueError("Unsupported demo.json format")
    text = (root / "environment.yml").read_text(encoding="utf-8")
    try:
        data = json.loads(text)
    except ValueError:
        data = _vendor(root, "PyYAML", "yaml").safe_load(text)
    python, wrapper, prefix = _prepare(root, config, data, manager, existing)
    launch = _launcher(launcher if launcher is not None else config["launcher"])
    target = config["target"]
    command = [part.replace("{python}", str(python)).replace("{target}", target or "") for part in launch]
    env = os.environ.copy()
    env.update({k: str(v) for k, v in data.get("variables", {}).items()})
    env["PATH"] = str(python.parent) + os.pathsep + env.get("PATH", "")
    # Venv activation is unnecessary, but subprocesses should find its Python.
    if (prefix / "pyvenv.cfg").exists():
        env["VIRTUAL_ENV"] = str(prefix)
    env.pop("PYTHONHOME", None)
    env["JUPYTER_PREFER_ENV_PATH"] = "1"
    return subprocess.call([*wrapper, *command, *arguments], cwd=root, env=env)


if __name__ == "__main__":
    try:
        sys.exit(_launch(sys.argv[1:]))
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        print("[demo] " + str(error), file=sys.stderr)
        sys.exit(1)
