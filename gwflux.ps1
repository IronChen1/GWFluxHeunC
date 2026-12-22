# Load once with: . .\gwflux.ps1
# $f = gwflux(0.9,6,0.1,0.9396926207859084,2,2,0,0,-2,@{angular='spectral'})
# $f.flux_inf
# $f.flux_hor
function gwflux {
    # Parentheses in PowerShell pass one array. Also accept space-separated arguments.
    $values = $args
    if ($values.Count -eq 1 -and $values[0] -is [array]) {
        $values = $values[0].Clone()
    }
    if ($values.Count -notin @(8, 9, 10)) {
        throw 'Usage: gwflux(a,p,e,xI,ell,m,n,k,s,$setting). Both s and $setting are optional.'
    }

    # In command syntax, negative numbers can arrive as strings. Never round mode indices.
    $culture = [System.Globalization.CultureInfo]::InvariantCulture
    for ($i = 0; $i -lt $values.Count -and $i -lt 9; $i++) {
        if ($values[$i] -is [string]) {
            if ($i -lt 4) {
                $values[$i] = [double]::Parse($values[$i], [System.Globalization.NumberStyles]::Float, $culture)
            } else {
                $values[$i] = [int]::Parse($values[$i], $culture)
            }
        }
    }

    $python = Get-Command -Name python, python3, py -ErrorAction SilentlyContinue | Select-Object -First 1
    if (-not $python) { throw 'Install Python 3 and add it to PATH.' }
    $scriptPath = Join-Path $PSScriptRoot 'gwflux.py'
    $json = ConvertTo-Json -InputObject $values -Depth 12 -Compress -ErrorAction Stop
    # Base64 avoids different native argument quoting rules in PowerShell 5.1 and 7.
    $payload = [Convert]::ToBase64String([Text.Encoding]::UTF8.GetBytes($json))
    $reply = & $python $scriptPath --json $payload
    if ($LASTEXITCODE -ne 0) { throw "gwflux failed with exit code $LASTEXITCODE. See the diagnostic above." }
    if (-not $reply) { throw 'gwflux returned no data.' }
    ConvertFrom-Json -InputObject ($reply -join "`n") -ErrorAction Stop
}
