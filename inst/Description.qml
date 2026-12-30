import QtQuick
import JASP.Module

Description
{
	title		: qsTr("Bayes Factor Functions (NeoR)")
	description	: qsTr("This module offers Bayes factor functions.")
	icon		: "analysis-bayes-factor-functions.svg"
	requiresData: false
	hasWrappers:  false
	preloadData:  false

	GroupTitle
	{
		title:	qsTr("Z-Tests")
		icon:	"analysis-classical-ttest.svg"
	}

	Analysis
	{
		title:	qsTr("One Sample Z-Test")
		func:	"bffOneSampleZTest"
	}

	Analysis
	{
		title:	qsTr("Independent Samples Z-Test")
		func:	"bffIndependentSamplesZTest"
	}

	GroupTitle
	{
		title:	qsTr("T-Tests")
		icon:	"analysis-bayesian-ttest.svg"
	}

	Analysis
	{
		title:	qsTr("One Sample T-Test")
		func:	"bffOneSampleTTest"
	}

	Analysis
	{
		title:	qsTr("Independent Samples T-Test")
		func:	"bffIndependentSamplesTTest"
	}

	GroupTitle
	{
		title:	qsTr("Regression")
		icon:	"analysis-bayesian-regression.svg"
	}

	// Commented out upstream (not active): bffCorrelation, bffRegression

	Analysis
	{
		title:	qsTr("ANOVA")
		func:	"bffANOVA"
	}

	GroupTitle
	{
		title: qsTr("Frequencies")
		icon: "analysis-bayesian-crosstabs.svg"
	}

	// Commented out upstream (not active): bffBinomialTest

	Analysis
	{
		title:	qsTr("Chi² Test")
		func:	"bffChi2"
	}
}
