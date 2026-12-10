<?php

set_error_handler("basic_error_handler");
declare(ticks = 1);

//functions
require_once("functions.php");
require_once("genomics.php");

//classes
require_once("ToolBase.php");
require_once("Matrix.php");
require_once("db.php");
require_once("FastaIndex.php");


//basic error_handler for all libraries, reports only E_USER_ERROR
function basic_error_handler($level, $message, $file, $line, $context="")
{
	//prevent PHP's default error handler from exposing URL credentials
	if (function_exists("redact_url_credentials"))
	{
		$redacted = redact_url_credentials($message);
		if ($redacted!==$message)
		{
			if (($level & E_USER_ERROR) || (error_reporting() & $level))
			{
				fwrite(STDERR, "PHP error ($level): '$redacted' in $file:$line.\n");
			}

			//preserve fatal error behavior
			if ($level & (E_USER_ERROR | E_RECOVERABLE_ERROR))
			{
				exit(255);
			}

			return true;
		}
	}

	if ($level & E_USER_ERROR)
	{
		if (!is_array($message))
		{
			$message = array($message);
		}

		$handle = fopen2('php://stderr', 'w');
		foreach($message as $line)
		{
			fwrite($handle,"ERROR: ".nl_trim($line)."\n");
		}
		fclose($handle);
	}

	return false; //use PHP's error handler afterwards
}
?>
