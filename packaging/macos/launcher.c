/*
 * The launcher of GenomeLens.app (milestone C16, 2026-11-23): the one program in the bundle that is not Python.
 *
 * It finds the Python that travels inside the app (../Resources/python, beside this file's own folder), sets the few variables the
 * program needs, and replaces itself with `python3.13 -m genomelens <arguments>`, so the app, a terminal and `genomelens` on a
 * checkout all run the same code. With no argument it runs `web`: the local page, opened in the browser.
 *
 *   GenomeLens                          the local web page
 *   GenomeLens serve --port 8766        the local API
 *   GenomeLens worker <genome> ...      one analysis, as the page and the API start it
 *   GenomeLens setup --help             the reference data
 *
 * What it sets, unless the caller already did:
 *   GENOMELENS_HOME        ~/Library/Application Support/GenomeLens (an installed copy refuses to run without one)
 *   PYTHONPYCACHEPREFIX    ~/Library/Caches/GenomeLens/pycache (the bundle is sealed by its signature, so Python must not write into it)
 * What it removes: PYTHONHOME and PYTHONPATH (the app is not to read someone else's Python), and it sets PYTHONNOUSERSITE.
 * It opens no connection, writes no file and reads nothing but its own path.
 */
#include <libgen.h>
#include <limits.h>
#include <mach-o/dyld.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#define PYTHON_VERSION "3.13"

static void default_env(const char *name, const char *home, const char *tail) {
    if (getenv(name) && *getenv(name)) return;
    char value[PATH_MAX];
    snprintf(value, sizeof value, "%s/%s", home, tail);
    setenv(name, value, 1);
}

int main(int argc, char **argv) {
    char exe[PATH_MAX], real[PATH_MAX], folder[PATH_MAX], python[PATH_MAX];
    uint32_t size = sizeof exe;
    if (_NSGetExecutablePath(exe, &size) != 0 || !realpath(exe, real)) {
        fprintf(stderr, "GenomeLens: cannot find where it is\n");
        return 127;
    }
    strlcpy(folder, dirname(real), sizeof folder);                       /* .../GenomeLens.app/Contents/MacOS */
    snprintf(python, sizeof python, "%s/../Resources/python/bin/python" PYTHON_VERSION, folder);
    if (access(python, X_OK) != 0) {
        fprintf(stderr, "GenomeLens: the Python inside this app is missing (%s)\n", python);
        return 127;
    }

    const char *home = getenv("HOME");
    if (home && *home) {
        default_env("GENOMELENS_HOME", home, "Library/Application Support/GenomeLens");
        default_env("PYTHONPYCACHEPREFIX", home, "Library/Caches/GenomeLens/pycache");
    }
    unsetenv("PYTHONHOME");
    unsetenv("PYTHONPATH");
    setenv("PYTHONNOUSERSITE", "1", 1);

    int extra = argc > 1 ? argc - 1 : 1;                                 /* no argument: run `web` */
    char **args = calloc((size_t)extra + 5, sizeof *args);
    if (!args) return 127;
    int n = 0;
    args[n++] = python;
    args[n++] = "-m";
    args[n++] = "genomelens";
    if (argc > 1) for (int i = 1; i < argc; i++) args[n++] = argv[i];
    else args[n++] = "web";
    args[n] = NULL;
    execv(python, args);
    perror("GenomeLens: cannot start its Python");
    return 127;
}
