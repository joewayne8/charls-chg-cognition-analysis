# CHARLS data access

The China Health and Retirement Longitudinal Study (CHARLS) source data are not redistributed with this code package. They must be obtained separately by an authorized user under the CHARLS registration, application, citation, and data-use conditions in force at the time of access.

User-supplied access portal:

<https://charls.charlsdata.com/users/profile/index/zh-cn.html>

This package expects authorized local copies of the 2011/12 questionnaire and blood releases and the 2013, 2015, 2018, and 2020 releases. Configure their locations with the environment variables listed in `README.md` or place them in the ignored local directory `data/charls/` using the expected filenames.

The source archives, extracted `.dta` files, participant-level intermediate files, and any derived row-level dataset must remain outside version control and must not be uploaded with this package. The analysis scripts extract required columns into memory and write only aggregate quality-control summaries, diagnostics, and model estimates.

Because CHARLS controls access to the source data, possession of this code package alone is not sufficient for a full real-data rerun.

