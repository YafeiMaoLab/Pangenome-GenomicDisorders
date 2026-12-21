from pathlib import Path
import shutil


class AnnotationOutputs:
    def __init__(self, config, module, base, key="output_dir"):
        self.config = dict(config)
        self.keep = self.config.pop("keep_core_intermediates", False)
        if type(self.keep) is not bool:
            raise ValueError("keep_core_intermediates must be true or false")
        self.root = (Path(base) / Path(self.config[key]).expanduser()).resolve()
        self.work = self.root / (".graphanno_" + module)
        self.marker = self.work / ".managed"
        self.config[key] = str(self.work)
        self.files = {}
        self.check()

    def check(self):
        if self.work.is_symlink() or (self.work.exists() and
                (self.marker.is_symlink() or not self.marker.is_file()
                 or self.marker.read_text() != str(self.work))):
            raise ValueError(f"Refusing unmanaged work directory: {self.work}")

    def start(self):
        self.check()
        if not self.work.exists():
            self.work.mkdir(parents=True)
            self.marker.write_text(str(self.work))
        (self.work / ".published").unlink(missing_ok=True)

    def add(self, relative, core=False):
        if core and not self.keep:
            return
        path = Path(relative)
        if path.is_absolute() or '..' in path.parts:
            raise ValueError(f"Invalid output path: {path}")
        dest = self.root / 'core_intermediates' if core else self.root
        self.files[str(dest / path)] = self.work / path

    def publish(self):
        self.check()
        for name, src in self.files.items():
            dst = Path(name)
            if not src.is_file() or not src.resolve().is_relative_to(self.work):
                raise ValueError(f"Invalid result source: {src}")
            if dst.is_symlink() or dst.parent.resolve() != dst.parent:
                raise ValueError(f"Unexpected output link: {dst}")
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)
            if dst.stat().st_size != src.stat().st_size:
                raise IOError(f"Incomplete output: {dst}")
        (self.work / ".published").touch()

    def finish(self):
        self.check()
        if not self.work.exists():
            return
        if (self.work / ".published").is_file() and all(
                Path(p).is_file() and not Path(p).is_symlink() for p in self.files):
            shutil.rmtree(self.work)
        elif set(self.work.iterdir()) == {self.marker}:
            self.marker.unlink()
            self.work.rmdir()
