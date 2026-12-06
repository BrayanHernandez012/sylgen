# Installation

## Requirements

To clone the repository, install Git. To run SylGen, install Python 3.10 or later and Bash. The project has no external Python dependencies, so no `pip install` step is required.

## Clone the repository

Choose one of the following methods. Each command downloads the repository into a directory named `sylgen`, enters that directory and makes the `sylgen` launcher executable. The parts are joined with `&&`, which means each step runs only if the previous one succeeds.

### HTTPS

HTTPS downloads the public repository over a standard secure web connection. It is the simplest option if you have not configured SSH access or GitHub CLI.

```sh
git clone https://github.com/BrayanHernandez012/sylgen.git && cd sylgen && chmod +x sylgen
```

### SSH

SSH downloads the repository using an SSH key. Use it if you have added a key to your GitHub account and configured SSH access on your computer.

```sh
git clone git@github.com:BrayanHernandez012/sylgen.git && cd sylgen && chmod +x sylgen
```

### GitHub CLI

GitHub CLI (`gh`) asks the installed GitHub command-line tool to clone the repository. Use it if `gh` is installed; sign in with GitHub CLI if authentication is needed for the repository.

```sh
gh repo clone BrayanHernandez012/sylgen && cd sylgen && chmod +x sylgen
```

In each command, the clone procedure creates a local copy of the repository. `cd sylgen` changes the current directory to that copy. `chmod +x sylgen` adds permission to execute the launcher, allowing it to be run as a program.

## Optional: create a symbolic link

To run `sylgen` from any directory, create a symbolic link in `~/.local/bin`. Run these commands from the root of the cloned repository.

```sh
mkdir -p ~/.local/bin
ln -s "$(pwd)/sylgen" ~/.local/bin/sylgen
```

`mkdir -p ~/.local/bin` creates the `.local/bin` directory inside your home directory if it does not exist; if it already exists, the command leaves it in place. The `~` symbol means your home directory.

`pwd` prints the full path of the current directory. The shell substitutes that path into `$(pwd)/sylgen`, identifying the launcher in the repository. `ln -s` creates a symbolic link named `sylgen` inside `~/.local/bin` that points to that launcher. A symbolic link acts like a shortcut; it does not copy the file.

The link makes the launcher available as `~/.local/bin/sylgen`. To run it by typing only `sylgen`, make sure `~/.local/bin` is in your `PATH`, the list of directories your shell searches for commands.
