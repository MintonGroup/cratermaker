.. _download:

############################
Download Cratermaker Desktop
############################

The standalone **Cratermaker Desktop** application (``cratermaker-gui``) provides an interactive 3D planetary surface, impact cratering, and regolith evolution workbench with native GPU rendering—no Python environment or compiler toolchain required.

.. note::

    Looking for the **Python library and CLI** (``import cratermaker`` / ``cratermaker`` command) for scripting, notebooks, or HPC batch jobs? Install via ``pip install cratermaker``—see :ref:`ug-installation` for full setup details.

Standalone Desktop Installers
=============================

Select the installer matching your operating system and processor architecture from the latest release:

.. list-table::
   :header-rows: 1
   :widths: 26 16 34 24

   * - Operating System
     - Architecture
     - Installer Download
     - Format & Scope
   * - **macOS 14+** (Sonoma or newer)
     - Apple Silicon (``arm64``)
     - `Cratermaker-macos-arm64.pkg <https://github.com/MintonGroup/cratermaker/releases/latest/download/Cratermaker-macos-arm64.pkg>`__
     - ``.pkg`` → ``/Applications/Cratermaker.app``
   * - **Windows 10 / 11**
     - 64-bit (``x86_64``)
     - `Cratermaker-windows-x64.msi <https://github.com/MintonGroup/cratermaker/releases/latest/download/Cratermaker-windows-x64.msi>`__
     - ``.msi`` → Per-user (no Admin UAC required)
   * - **Ubuntu 22.04+ / Debian 12+**
     - 64-bit (``amd64`` / ``x86_64``)
     - `cratermaker_amd64.deb <https://github.com/MintonGroup/cratermaker/releases/latest/download/cratermaker_amd64.deb>`__
     - ``.deb`` system package
   * - **Ubuntu 22.04+ / Debian 12+**
     - ARM64 (``arm64`` / ``aarch64``)
     - `cratermaker_arm64.deb <https://github.com/MintonGroup/cratermaker/releases/latest/download/cratermaker_arm64.deb>`__
     - ``.deb`` system package
   * - **RHEL / Rocky / AlmaLinux 9+ & Fedora**
     - 64-bit (``x86_64``)
     - `cratermaker.x86_64.rpm <https://github.com/MintonGroup/cratermaker/releases/latest/download/cratermaker.x86_64.rpm>`__
     - ``.rpm`` system package
   * - **RHEL / Rocky / AlmaLinux 9+ & Fedora**
     - ARM64 (``aarch64``)
     - `cratermaker.aarch64.rpm <https://github.com/MintonGroup/cratermaker/releases/latest/download/cratermaker.aarch64.rpm>`__
     - ``.rpm`` system package

**Release verification & archive links**:
`SHA256SUMS.txt <https://github.com/MintonGroup/cratermaker/releases/latest/download/SHA256SUMS.txt>`__ |
`release-manifest.json <https://github.com/MintonGroup/cratermaker/releases/latest/download/release-manifest.json>`__ |
`All GitHub Releases <https://github.com/MintonGroup/cratermaker/releases>`__

Platform Installation Instructions
==================================

.. tab:: macOS (Apple Silicon)

    1. Download `Cratermaker-macos-arm64.pkg <https://github.com/MintonGroup/cratermaker/releases/latest/download/Cratermaker-macos-arm64.pkg>`__.
    2. Open the ``.pkg`` file and follow the macOS Installer prompts to install **Cratermaker** into ``/Applications``.
    3. Launch **Cratermaker** from Launchpad, Spotlight, or ``/Applications/Cratermaker.app`` (or double-click any ``.vtksz`` surface scene file).

    .. tip::

        **Unsigned pre-release builds**: If macOS Gatekeeper displays an *"unidentified developer"* prompt when opening an unsigned test build, open **System Settings → Privacy & Security** and click **Open Anyway**, or clear the download quarantine attribute in Terminal:

        .. code-block:: console

            sudo installer -pkg ~/Downloads/Cratermaker-macos-arm64.pkg -target /
            xattr -dr com.apple.quarantine /Applications/Cratermaker.app

.. tab:: Windows (64-bit)

    1. Download `Cratermaker-windows-x64.msi <https://github.com/MintonGroup/cratermaker/releases/latest/download/Cratermaker-windows-x64.msi>`__.
    2. Double-click the ``.msi`` installer. Because Cratermaker uses a per-user installation scope (``%LOCALAPPDATA%\Programs\Cratermaker``), no Administrator elevation is required on managed university or government workstations.
    3. Launch **Cratermaker** from the Windows Start Menu or double-click any ``.vtksz`` scene file.

    .. tip::

        **Unsigned builds & Windows SmartScreen**: If Microsoft Defender SmartScreen displays *"Windows protected your PC"* on an unsigned installer, click **More info** and then **Run anyway** after verifying the file's SHA-256 checksum below.

.. tab:: Ubuntu / Debian (.deb)

    Install with ``apt`` so required Vulkan and windowing libraries (``libvulkan1``, ``libxkbcommon0``) are resolved automatically:

    .. code-block:: console

        # 64-bit Intel / AMD (x86_64 / amd64)
        sudo apt update
        sudo apt install ./cratermaker_amd64.deb

        # 64-bit ARM (aarch64 / arm64)
        sudo apt update
        sudo apt install ./cratermaker_arm64.deb

    Then launch **Cratermaker** from your desktop application menu or run ``cratermaker-gui`` in a terminal.

.. tab:: RHEL / Rocky / Fedora (.rpm)

    Install with ``dnf`` so required runtime packages (``vulkan-loader``, ``libxkbcommon``) are pulled automatically:

    .. code-block:: console

        # 64-bit Intel / AMD (x86_64)
        sudo dnf install ./cratermaker.x86_64.rpm

        # 64-bit ARM (aarch64)
        sudo dnf install ./cratermaker.aarch64.rpm

    Then launch **Cratermaker** from your desktop application menu or run ``cratermaker-gui`` in a terminal.

Verifying Installer Checksums (SHA-256)
=======================================

Every release publishes a ``SHA256SUMS.txt`` file alongside the installers. To verify your download before installing:

**macOS & Linux**:

.. code-block:: console

    curl -LO https://github.com/MintonGroup/cratermaker/releases/latest/download/SHA256SUMS.txt
    shasum -a 256 --ignore-missing -c SHA256SUMS.txt

**Windows PowerShell**:

.. code-block:: powershell

    Invoke-WebRequest -Uri "https://github.com/MintonGroup/cratermaker/releases/latest/download/SHA256SUMS.txt" -OutFile SHA256SUMS.txt
    Get-FileHash .\Cratermaker-windows-x64.msi -Algorithm SHA256
    Get-Content .\SHA256SUMS.txt

In-App Version Updates
======================

Cratermaker Desktop checks ``release-manifest.json`` on GitHub Releases asynchronously in the background at startup:

- When a newer version is published, a non-intrusive **Update vX.Y.Z** notification pill appears in the top header bar.
- **macOS (``.pkg``) & Windows (``.msi``)**: Clicking **Download & Install Update** streams the platform installer, **verifies its SHA-256 digest** against the release manifest before execution, and launches the native system installer.
- **Linux (``.deb`` / ``.rpm``)**: Displays the one-line ``sudo apt install`` or ``sudo dnf upgrade`` command and opens the release downloads page so package-manager ownership of ``/usr`` is preserved cleanly.
- You can trigger a manual check or disable automatic startup update checks at any time via the **Updates...** button in the right sidebar.
