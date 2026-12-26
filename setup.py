from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext
import subprocess
import os
import shutil
import sys
import sysconfig
from pathlib import Path


# Some prebuilt Python distributions name a compiler absent on the host.
for var, fallback in (("CC", "cc"), ("CXX", "c++")):
    compiler = sysconfig.get_config_var(var)
    if compiler and not shutil.which(compiler.split()[0]) and shutil.which(fallback):
        os.environ.setdefault(var, fallback)


class EmbedExamples(build_ext):
    def build_extensions(self):
        subprocess.run([sys.executable, "scripts/embed.py",
                        str(Path(self.build_temp) / "examples.inc")], check=True)
        for ext in self.extensions:
            ext.include_dirs.append(self.build_temp)
            ext.depends.append(str(Path(self.build_temp) / "examples.inc"))
        super().build_extensions()


sources = ["src/" + s + ".cpp" for s in
           ("bindings", "api", "study", "project", "schema", "optimize", "network", "bem")]
setup(name="acusim", version="0.1.0", python_requires=">=3.10",
      license_files=["vendor/json11/LICENSE.txt"],
      description="Small-signal loudspeaker network and radiation simulator",
      packages=["acusim"], package_dir={"": "python"},
      cmdclass={"build_ext": EmbedExamples},
      ext_modules=[Extension("acusim._native", sources + ["vendor/json11/json11.cpp"],
                             include_dirs=["include", "vendor/json11"],
                             language="c++", extra_compile_args=["-O3", "-std=c++20", "-pthread"],
                             extra_link_args=["-pthread"])])
