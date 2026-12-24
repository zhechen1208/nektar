<?xml version="1.0" encoding="utf-8"?>
<test>
    <description>Explicit GJP on a 3DH1D manufactured solution with nonzero Fourier modes</description>
    <executable>IncNavierStokesSolver</executable>
    <parameters>-P NumSteps=10 -I GJPStabilisation=Explicit manufactured_3DH1D.xml</parameters>
    <files>
        <file description="Session File">manufactured_3DH1D.xml</file>
    </files>
    <metrics>
        <metric type="L2" id="1">
            <value variable="u" tolerance="1e-9">8.6411e-05</value>
            <value variable="v" tolerance="1e-9">8.6411e-05</value>
            <value variable="w" tolerance="1e-9">8.56608e-05</value>
            <value variable="p" tolerance="1e-7">0.00222096</value>
        </metric>
    </metrics>
</test>
