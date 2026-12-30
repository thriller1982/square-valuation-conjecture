$ErrorActionPreference="Stop"
Set-Location $PSScriptRoot
Add-Type -Path ./Audit.cs -CompilerOptions '/optimize+'
foreach($n in 2,4,6,8,10,12,14){[Audit]::Run($n)}
