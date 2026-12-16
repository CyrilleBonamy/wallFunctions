/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 CNRS, UGA, Grenoble INP
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of roughWallFunctions, a library of rough-wall
    boundary conditions for OpenFOAM.

    roughWallFunctions is free software: you can redistribute it and/or
    modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    roughWallFunctions is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with roughWallFunctions.  If not, see
    <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "aupoixOmegaWallFunctionFvPatchScalarField.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "roughWallFunctionTools.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void aupoixOmegaWallFunctionFvPatchScalarField::writeLocalEntries(Ostream& os)
const
{
    os.writeEntry("kn", kn_);
    os.writeEntry("correlation", correlation_);
}


scalar aupoixOmegaWallFunctionFvPatchScalarField::wallValuePlus
(
    const scalar knPlus
) const
{
    // Aupoix (2015), Eq. (24) (Nikuradse) or Eq. (25) (Colebrook).
    // The first term tends to the smooth-wall value for ks+ -> 0. Both
    // correlations divide by a power of ks+ (up to 1/ks+^4), so ks+ is
    // bounded below by 1e-3; SMALL, used for k, would overflow.
    const scalar ksP = max(knPlus, 1e-3);

    if (correlation_ == "Nikuradse")
    {
        return 400000/pow4(ksP)/tanh(10000/(3*pow3(ksP)))
          + 70/ksP*(1 - exp(-ksP/300));
    }

    return 300/sqr(ksP)/tanh(15/(4*ksP))
      + 191/ksP*(1 - exp(-ksP/250));
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    kn_(1e-6),
    correlation_("Nikuradse")
{
    roughWall::checkWallPatch(patch());
}


aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const aupoixOmegaWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    kn_(ptf.kn_),
    correlation_(ptf.correlation_)
{
    roughWall::checkWallPatch(patch());
}


aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    kn_(roughWall::readKn(dict)),
    correlation_(roughWall::readAupoixCorrelation(dict))
{
    roughWall::checkWallPatch(patch());

    // apply zero-gradient condition on start-up
    this->operator==(patchInternalField());
}


aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const aupoixOmegaWallFunctionFvPatchScalarField& kwfpsf
)
:
    aupoixOmegaWallFunctionFvPatchScalarField(kwfpsf, kwfpsf.internalField())
{}


aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const aupoixOmegaWallFunctionFvPatchScalarField& kwfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(kwfpsf, iF),
    kn_(kwfpsf.kn_),
    correlation_(kwfpsf.correlation_)
{
    roughWall::checkWallPatch(patch());
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void aupoixOmegaWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const turbulenceModel& turbModel = roughWall::turbulence(*this);

    scalarField newOmegaValues(this->patchInternalField());

    const label patchi = patch().index();

    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    // friction velocity
    const tmp<scalarField> tutauw =
        roughWall::frictionVelocity(turbModel, patchi);
    const scalarField& utauw = tutauw();

    // Set omega values on patch
    forAll(utauw, facei)
    {
        const scalar utau = utauw[facei];
        // roughness Reynolds number
        const scalar knPlus = kn_*utau/nuw[facei];

        // new value for omega on patch face, Aupoix (2015)
        newOmegaValues[facei] = wallValuePlus(knPlus)*sqr(utau)/nuw[facei];
    }
    this->operator==(newOmegaValues);

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void aupoixOmegaWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
    fvPatchField<scalar>::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    aupoixOmegaWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
